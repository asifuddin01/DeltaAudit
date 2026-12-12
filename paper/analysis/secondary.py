"""Secondary analyses of the provenance study (paper/analysis/secondary_plan.md), written and committed
before the primary results were read (the author's decision of 2026-12-09, docs/DECISIONS.md).

Each item writes paper/analysis/results/secondary/<item>.json (and per-gene .npz files) and is skipped
if its JSON exists, so a stopped run resumes. Items still running at the deadline of the plan are
stopped and written as cut. Run on the Mac from the repo root, after the commit, with the items of one
stream in the order of the plan:
  PYTHONPATH=src:paper/analysis caffeinate -i .venv/bin/python paper/analysis/secondary.py real [items]
On synthetic data, at tiny settings: secondary.py synthetic. Tests: tests/test_secondary.py.
"""

import csv
import hashlib
import json
import math
import sys
import time
from collections import Counter
from datetime import UTC, datetime, timedelta, timezone
from pathlib import Path

import confirmatory as cf
import gates as gt
import numpy as np
import provenance as pv
import screens as sc
from graph_premise import MIN_J, PHENOTYPE, TOP_K

from deltaaudit.eval.metrics import pearson_or_zero

OUT = cf.OUT / "secondary"
SEED, N_FOLDS, DELTA = cf.SEED, cf.N_FOLDS, cf.DELTA
# the logged output of the primary run (results/logs/primary.log, 2026-12-09)
PRIMARY_SHA = "305355ef9a8c9e2df5c3793e6d8f9b7487e6842438d69f4bc8152912ea24af74"
DEADLINE = datetime(2026, 12, 12, 22, 0, tzinfo=timezone(timedelta(hours=6)))
CORUM = Path("data/raw/corum/corum_human_5.3/corum_humanComplexes_5.3.txt")
LEVELS = (1, 2, 4, 8, 16, 32)
SETTINGS = (("k", 5), ("k", 10), ("k", 50), ("tau", 0.0), ("tau", 0.05), ("tau", 0.2), ("propagated", None))  # fmt: skip
LAMBDAS = (0.1, 1.0, 10.0, 100.0, 1000.0)
DIMS = (8, 16, 32, 64)
# the screens' own papers, as reference keys (Amendment 10), and the second dating (plan, item 4)
OWN = {"replogle": {"PMID:35688146"}, "nadig": {"PMID:39005298", "PMID:40259084"}}
LATER = {"replogle": 34920475, "nadig": 38706110}
ITEMS = ("from_primary", "corum", "rq3_controls", "rq2_versions", "cluster_disjoint", "thinning",
         "settings", "metrics", "predictors", "pc8_screens", "rq5")  # fmt: skip
# the plan's settings; synthetic_context() makes them tiny
CFG: dict = {"repeats": cf.REPEATS, "repeats_rq1": cf.REPEATS_RQ1, "draws": 10, "null": cf.N_NULL,
             "p_null": 3, "thin_repeats": 2, "pc8_reps": 5, "boot": cf.B, "theta1_repeats": 5,
             "pred_rq1_repeats": 2, "pred_draws": 5, "placebo_graphs": 10, "deadline": DEADLINE}  # fmt: skip


class Cut(Exception):
    """The plan's deadline passed while the item ran."""


def check() -> None:
    if CFG["deadline"] is not None and datetime.now(UTC) > CFG["deadline"]:
        raise Cut


T0 = time.time()


def log(msg: str) -> None:
    print(f"[{time.time() - T0:7.0f} s] {msg}", flush=True)


# --- small pure functions (tests/test_secondary.py) -----------------------------------------
def interval(est: float, boot) -> dict:
    return {"estimate": float(est), "ci95": cf.percentile(boot, 0.95)}


def pooled_weighted(
    ds, ws, labels, n_boot: int, seed: int = SEED
) -> tuple[float, np.ndarray]:
    """Equal-weight mean over screens of each screen's weighted mean, with the primary's union draws."""
    labs, draws, k = cf.union_draws(labels, n_boot, seed)
    mult, means = cf.draw_counts(draws, k), []
    for d, w, lab in zip(ds, ws, labs, strict=True):
        num = mult @ np.bincount(lab, weights=w * d, minlength=k)
        den = mult @ np.bincount(lab, weights=w, minlength=k)
        means.append(
            np.divide(num, den, out=np.full(len(draws), np.nan), where=den > 0)
        )
    est = float(
        np.mean([np.sum(w * d) / np.sum(w) for d, w in zip(ds, ws, strict=True)])
    )
    return est, np.nanmean(np.vstack(means), axis=0)


def remove_matched_aspect(full: pv.Sets, kept: pv.Sets, rng, aspect: dict, fallbacks: list | None = None) -> pv.Sets:  # fmt: skip
    """pv.remove_matched with substitutes of the same GO aspect as the removed term; where none of that
    aspect is left, the closest of any aspect (appended to `fallbacks`)."""
    freq = Counter(t for s in full for t in s)
    order = dict(zip(sorted(freq), rng.random(len(freq)), strict=True))
    out = []
    for s, k in zip(full, kept, strict=True):
        pool = sorted(k)
        gone: set[str] = set()
        for t in sorted(s - k, key=order.__getitem__)[: len(pool)]:
            same = [c for c in pool if aspect.get(c) == aspect.get(t)]
            if not same and fallbacks is not None:
                fallbacks.append(t)
            c = min(
                same or pool, key=lambda c: (abs(math.log(freq[c] / freq[t])), order[c])
            )
            pool.remove(c)
            gone.add(c)
        left = sorted(s - gone - k)
        extra = len(s) - len(gone) - len(k)
        out.append(s - gone - {left[j] for j in rng.permutation(len(left))[:extra]})
    return out


def without_references(flagged: list[dict], refs: set) -> list[dict]:
    """Rows whose reference key is in `refs` removed; a pair with no row left is removed."""
    out = []
    for d in flagged:
        m = {t: [r for r in rs if r[1] not in refs] for t, rs in d.items()}
        out.append({t: rs for t, rs in m.items() if rs})
    return out


def rq2_graphs(flagged: list[dict]) -> dict:
    """The registered RQ2 graphs from rows (code, reference key, late): base, early (a pair with a row
    that is not late) and the blocks of Amendment 10."""
    real, cand = pv.blocks_by_reference(flagged, lambda r: r[2])
    return {"base": [set(d) for d in flagged], "real": real, "cand": cand,
            "early": [{t for t, rs in d.items() if not all(r[2] for r in rs)} for d in flagged]}  # fmt: skip


def early_without_phenotype(flagged: list[dict]) -> pv.Sets:
    """RQ5's restricted graph: pairs with a row that is neither late nor phenotype or interaction."""
    return [{t for t, rs in d.items() if any(not r[2] and r[0] not in PHENOTYPE for r in rs)} for d in flagged]  # fmt: skip


def read_ancestors(lines) -> tuple[dict, dict]:
    """is_a and part_of parents of each term, and alternative ids, from an obo file."""
    parents: dict = {}
    alt: dict = {}
    term = None
    for raw in lines:
        line = raw.strip()
        if line.startswith("["):
            term = None
        elif line.startswith("id: GO:"):
            term = line[4:]
            parents.setdefault(term, set())
        elif term and line.startswith("alt_id: "):
            alt[line[8:].split()[0]] = term
        elif term and line.startswith("is_a: "):
            parents[term].add(line[6:].split()[0])
        elif term and line.startswith("relationship: part_of "):
            parents[term].add(line.split()[2])
    return parents, alt


def propagate(sets: pv.Sets, parents: dict, alt: dict) -> pv.Sets:
    """Each gene's terms with all their is_a and part_of ancestors."""
    memo: dict = {}

    def up(t):
        if t not in memo:
            memo[t] = {t}
            for p in parents.get(t, ()):
                memo[t] = memo[t] | up(p)
        return memo[t]

    sys.setrecursionlimit(max(sys.getrecursionlimit(), 10_000))
    return [set().union(*(up(alt.get(t, t)) for t in s)) if s else set() for s in sets]


def thin_sets(sets: pv.Sets, idx, level: int, rng) -> pv.Sets:
    """At most `level` randomly chosen terms of each gene in idx; the other genes untouched."""
    out = list(sets)
    for i in idx:
        s = sorted(sets[i])
        if len(s) > level:
            out[i] = {s[j] for j in rng.permutation(len(s))[:level]}
    return out


def complex_units(nodes, complexes: list[set[str]]) -> np.ndarray:
    """A gene's unit: the largest complex that has it (ties: the first listed), else itself."""
    best: dict = {}
    for c, genes in enumerate(complexes):
        for g in genes:
            if g not in best or len(genes) > len(complexes[best[g]]):
                best[g] = c
    return np.unique([f"C{best[n]}" if n in best else f"G:{n}" for n in nodes], return_inverse=True)[1]  # fmt: skip


def fallback(s: np.ndarray, folds: np.ndarray, tau: float) -> np.ndarray:
    """Genes that the neighbour average predicts by the training mean: no training gene at positive
    similarity tau or more."""
    out = np.zeros(len(folds), bool)
    for f in np.unique(folds):
        test, train = np.flatnonzero(folds == f), np.flatnonzero(folds != f)
        sub = s[np.ix_(test, train)]
        out[test] = ~((sub >= tau) & (sub > 0)).any(axis=1)
    return out


def row_corr(a: np.ndarray, b: np.ndarray) -> np.ndarray:
    a = a - a.mean(axis=1, keepdims=True)
    b = b - b.mean(axis=1, keepdims=True)
    den = np.sqrt((a**2).sum(axis=1) * (b**2).sum(axis=1))
    return np.divide((a * b).sum(axis=1), den, out=np.zeros(len(a)), where=den > pv.TOL)


def _z(m: np.ndarray) -> np.ndarray:
    c = m - m.mean(axis=1, keepdims=True)
    sd = c.std(axis=1, keepdims=True)
    return np.divide(c, sd, out=np.zeros_like(c), where=sd > pv.TOL)


def metrics_of(pred, mu, y_test, keep_test) -> dict:
    """Per held-out gene: pspec_r (the primary metric); the correlation over the 20 measured genes with
    the largest |y - mu|; the correlation after the component along mu is removed from prediction and
    truth; and retrieval, one minus the normalized rank (ties counted half) of the true profile among
    the fold's held-out genes, 0.5 at chance. The last three use the measured genes other than the
    targets of the fold's held-out genes."""
    p, t = pred - mu, y_test - mu
    out = {"pspec": pearson_or_zero(p, t, keep_test, pv.TOL)[0]}
    cols = keep_test.all(axis=0)
    pc, tc = p[:, cols], t[:, cols]
    kk = min(20, tc.shape[1])
    top = np.argpartition(-np.abs(tc), kk - 1, axis=1)[:, :kk]
    rows = np.arange(len(tc))[:, None]
    out["top20"] = row_corr(pc[rows, top], tc[rows, top])
    u = mu[cols] / max(float(np.linalg.norm(mu[cols])), pv.TOL)
    yp, yt = pred[:, cols], y_test[:, cols]
    out["component_removed"] = row_corr(
        yp - np.outer(yp @ u, u), yt - np.outer(yt @ u, u)
    )
    c = _z(pc) @ _z(tc).T / pc.shape[1]
    d = np.diag(c)[:, None]
    rank = (c > d).sum(axis=1) + 0.5 * ((c == d).sum(axis=1) - 1)
    out["retrieval"] = 1 - rank / max(len(c) - 1, 1)
    return out


def loo_kernel_ridge(K: np.ndarray, Y: np.ndarray, lambdas=LAMBDAS):
    """Exact leave-one-out squared error of kernel ridge for each penalty; returns the best penalty and
    the eigendecomposition of K that predicts with it."""
    d, V = np.linalg.eigh(K)
    d = np.clip(d, 0.0, None)
    Z = V.T @ Y
    G = Z @ Z.T
    best = (np.inf, lambdas[0])
    for lam in lambdas:
        f = d / (d + lam)
        M = V * (1 - f)
        r2 = np.einsum("ij,ij->i", M @ G, M)
        h = (V**2) @ f
        best = min(best, (float(np.sum(r2 / np.maximum(1 - h, 1e-9) ** 2)), lam))
    return best[1], d, V


def loo_ridge(X: np.ndarray, Y: np.ndarray, lambdas=LAMBDAS) -> tuple[float, float]:
    """Best penalty and its exact leave-one-out squared error for ridge without intercept."""
    best = (np.inf, lambdas[0])
    for lam in lambdas:
        A = np.linalg.solve(X.T @ X + lam * np.eye(X.shape[1]), X.T)
        h = np.einsum("ij,ji->i", X, A)
        R = Y - X @ (A @ Y)
        best = min(
            best,
            (float(np.sum((R**2).sum(axis=1) / np.maximum(1 - h, 1e-9) ** 2)), lam),
        )
    return best[1], best[0]


# --- predictors, skill and benefit under several metrics -----------------------------------------
def kr_predict(K: np.ndarray, y: np.ndarray, test, train, mu) -> np.ndarray:
    """P1: kernel ridge from the training genes, penalty by exact leave-one-out error."""
    Y = y[train] - mu
    lam, d, V = loo_kernel_ridge(K[np.ix_(train, train)], Y)
    W = ((K[np.ix_(test, train)] @ V) / (d + lam)) @ V.T
    return mu + W @ Y


def embedding(
    s: np.ndarray, k: int = TOP_K, tau: float = MIN_J, dims: int = max(DIMS)
) -> np.ndarray:
    """P2's input: the released pipeline's GO graph (each gene's k most similar genes at similarity tau
    or more, over all genes, symmetric) and its spectral embedding (NaN rows for isolated genes).
    """
    from scipy import sparse

    from deltaaudit.data.go_graph import spectral_embedding

    n = len(s)
    k = min(k, n - 1)
    rank = s + pv._tie_breaker(s.shape)
    top = np.argpartition(-rank, k - 1, axis=1)[:, :k]
    rows = np.repeat(np.arange(n), k)
    vals = s[rows, top.ravel()]
    ok = vals >= tau
    adj = sparse.csr_matrix(
        (np.ones(int(ok.sum())), (rows[ok], top.ravel()[ok])), shape=(n, n)
    )
    return spectral_embedding(((adj + adj.T) > 0).astype(float).tocsr(), dims)


def p2_predict(E: np.ndarray, y: np.ndarray, test, train, mu) -> np.ndarray:
    """P2: ridge from the spectral embedding to the response, dimension and penalty by leave-one-out
    error on the training genes; a gene without an embedding gets the training mean."""
    test = np.asarray(test)
    ok = ~np.isnan(E[:, 0]) if E.shape[1] else np.zeros(len(E), bool)
    tr = train[ok[train]]
    out = np.tile(mu, (len(test), 1))
    if len(tr) < 3:
        return out
    Y = y[tr] - mu
    centre = E[tr].mean(axis=0)
    best = (np.inf, 0, LAMBDAS[0])
    for d in [x for x in DIMS if x <= E.shape[1]] or [E.shape[1]]:
        lam, err = loo_ridge(E[tr, :d] - centre[:d], Y)
        best = min(best, (err, d, lam))
    _, d, lam = best
    X = E[tr, :d] - centre[:d]
    beta = np.linalg.solve(X.T @ X + lam * np.eye(d), X.T @ Y)
    te = test[ok[test]]
    out[ok[test]] = mu + (E[te, :d] - centre[:d]) @ beta
    return out


def predictor(kind: str, prior: np.ndarray, y, k: int = TOP_K, tau: float = MIN_J):
    """na: the registered neighbour average (prior = similarity); kr: P1 (prior = similarity);
    p2: P2 (prior = spectral embedding); mean: the training mean."""
    if kind == "na":
        tie = pv._tie_breaker(prior.shape)
        return lambda te, tr, mu: pv.neighbour_average(prior, y, te, tr, k, tau, tie)
    if kind == "kr":
        K = prior + np.eye(len(prior))
        return lambda te, tr, mu: kr_predict(K, y, te, tr, mu)
    if kind == "p2":
        return lambda te, tr, mu: p2_predict(prior, y, te, tr, mu)
    return lambda te, tr, mu: np.tile(mu, (len(te), 1))


def skill_with(predict, y, keep, folds, metrics: bool = False) -> dict:
    """Per gene, when its fold is held out: pspec_r, and with metrics the others of metrics_of."""
    out: dict = {}
    for f in np.unique(folds):
        test, train = np.flatnonzero(folds == f), np.flatnonzero(folds != f)
        mu = y[train].mean(axis=0)
        pred = predict(test, train, mu)
        if metrics:
            m = metrics_of(pred, mu, y[test], keep[test])
        else:
            m = {
                "pspec": pearson_or_zero(pred - mu, y[test] - mu, keep[test], pv.TOL)[0]
            }
        for key, v in m.items():
            out.setdefault(key, np.zeros(len(y)))[test] = v
    return out


def benefit_with(
    kind, prior, y, keep, folds, perms, metrics=False, k=TOP_K, tau=MIN_J
) -> dict:
    """Skill with the prior minus the mean skill with the relabelled prior, for every metric."""
    obs = skill_with(predictor(kind, prior, y, k, tau), y, keep, folds, metrics)
    perm = (lambda p: prior[p]) if kind == "p2" else (lambda p: prior[np.ix_(p, p)])
    nulls = [
        skill_with(predictor(kind, perm(p), y, k, tau), y, keep, folds, metrics)
        for p in perms
    ]
    return {m: obs[m] - np.mean([x[m] for x in nulls], axis=0) for m in obs}


def prior_of(kind: str, sets: pv.Sets) -> np.ndarray:
    s = pv.similarity(sets)
    return embedding(s) if kind == "p2" else s


def thinned_skill(
    sets, y, keep, folds, level, tau, seed
) -> tuple[np.ndarray, np.ndarray]:
    """Skill of the neighbour average when each held-out gene keeps at most `level` of its terms, and
    the genes that fall back to the training mean."""
    out, fall = np.empty(len(y)), np.zeros(len(y), bool)
    for f in np.unique(folds):
        test, train = np.flatnonzero(folds == f), np.flatnonzero(folds != f)
        s = pv.similarity(
            thin_sets(sets, test, level, np.random.default_rng([*seed, int(f)]))
        )
        mu = y[train].mean(axis=0)
        pred = pv.neighbour_average(
            s, y, test, train, TOP_K, tau, pv._tie_breaker(s.shape)
        )
        out[test] = pearson_or_zero(pred - mu, y[test] - mu, keep[test], pv.TOL)[0]
        sub = s[np.ix_(test, train)]
        fall[test] = ~((sub >= tau) & (sub > 0)).any(axis=1)
    return out, fall


def thinned_benefit(
    sets, y, keep, folds, perms, level, tau, seed
) -> tuple[np.ndarray, np.ndarray]:
    """As pv.benefit, with the held-out genes thinned in the prior and in each relabelled prior."""
    obs, fall = thinned_skill(sets, y, keep, folds, level, tau, (*seed, 0))
    nulls = [thinned_skill([sets[i] for i in p], y, keep, folds, level, tau, (*seed, j + 1))[0]
             for j, p in enumerate(perms)]  # fmt: skip
    return obs - np.mean(nulls, axis=0), fall


# --- helpers over the screens ----------------------------------------------------------------------
def view(ctx) -> tuple:
    S = ctx["screens"]
    names = [s["name"] for s in S]
    return S, names, {s["name"]: s["scored"] for s in S}, {s["name"]: s["labels"][s["scored"]] for s in S}  # fmt: skip


def fold_random(s, r: int) -> np.ndarray:
    """The primary's random folds of RQ2 to RQ4 (repeat r)."""
    return cf.equal_folds(
        len(s["y"]), np.random.default_rng([SEED, 40 + s["si"], 400 + r])
    )


def folds_rq1(
    s, r: int, labels=None, stream: int = 300
) -> tuple[np.ndarray, np.ndarray]:
    """The primary's RQ1 folds (repeat r): shuffled cluster-disjoint, and random of the same sizes."""
    rng = np.random.default_rng([SEED, 40 + s["si"], stream + r])
    cd = pv.shuffled_cluster_folds(
        s["labels"] if labels is None else labels, N_FOLDS, rng
    )
    return cd, pv.random_folds(np.bincount(cd), rng)


def perms_of(s) -> list:
    """The primary's null priors of the screen."""
    return gt.null_perms(s["full"], CFG["null"], (SEED, 40 + s["si"]))


def bene(s, sets, folds, perms, k: int = TOP_K, tau: float = MIN_J) -> np.ndarray:
    return pv.benefit(pv.similarity(sets), s["y"], s["keep"], folds, perms, k, tau)


def pool(d: dict, names, labs) -> dict:
    est, boot = cf.pooled([d[n] for n in names], [labs[n] for n in names])
    return interval(est, boot) | {
        "per_screen": {n: float(np.mean(d[n])) for n in names}
    }


def pool_ratio(num: dict, den: dict, names, labs) -> dict:
    a, ab = cf.pooled([num[n] for n in names], [labs[n] for n in names])
    b, bb = cf.pooled([den[n] for n in names], [labs[n] for n in names])
    return {"estimate": a / b, "ci95": cf.percentile(ab / bb, 0.95)}


def margin_of(ctx, names) -> float:
    S, _, scored, _ = view(ctx)
    return DELTA * float(
        np.mean([ctx["per"][n]["b_full"][scored[n]].mean() for n in names])
    )


def primary_placebos(ctx, q: str, names) -> np.ndarray:
    return np.mean([ctx["per"][n][f"placebo_{q}"] for n in names], axis=0)


def contrast(ctx, d: dict, names, q: str | None) -> dict:
    """A secondary RQ2- or RQ3-type contrast over `names`: estimate and bootstrap 95% interval; with q,
    also calibrated by the primary's pooled placebos of q, its interval widened by their spread (the t
    interval of section 3.8 at 95%), and its share of the margin."""
    _, _, _, labs = view(ctx)
    lb = [labs[n] for n in names]
    est, boot = cf.pooled([d[n] for n in names], lb)
    out = interval(est, boot) | {"screens": list(names), "per_screen": {n: float(np.mean(d[n])) for n in names}}  # fmt: skip
    if q is not None:
        p = primary_placebos(ctx, q, names)
        k = len(np.unique(np.concatenate(lb)))
        cal, margin = est - float(p.mean()), margin_of(ctx, names)
        out["calibrated"] = {"estimate": cal, "ci95_widened": list(pv.widened_t_interval(cal, boot, float(p.std(ddof=1)), len(p), k, 0.95)),
                             "primary_placebo_mean": float(p.mean()), "primary_placebo_sd": float(p.std(ddof=1)),
                             "margin": margin, "share_of_margin": cal / margin}  # fmt: skip
    return out


def design(ctx, extra=None, x=None):
    """RQ4's design (primary: intercept, x, log effect, log cells, log1p control expression), x replaced
    or a column added."""
    per = ctx["per"]

    def columns(s, n):
        xv = per[n]["x"] if x is None else x[n]
        cols = [np.ones(len(s["y"])), xv, np.log(per[n]["effect"]), np.log(s["cells"]), np.log1p(s["control_expr"])]  # fmt: skip
        return np.column_stack(cols if extra is None else [*cols, extra[n]])

    return columns


def theta4_of(ctx, names, columns, b: dict | None = None) -> dict:
    """theta_4 (the coefficient of column 1 times its P10-P90 spread, mean over screens) with the
    primary's pooled bootstrap; b: per-gene benefits of each screen (default: the primary's).
    """
    S = {s["name"]: s for s in ctx["screens"]}
    xs, ys, sp, lb, est = [], [], [], [], []
    for n in names:
        m = S[n]["scored"]
        x = columns(S[n], n)[m]
        yv = (ctx["per"][n]["b_full"] if b is None else b[n])[m]
        xs.append(x)
        ys.append(yv)
        sp.append(cf.spread(x[:, 1]))
        lb.append(S[n]["labels"][m])
        est.append(float(cf.ols(x, yv)[1] * sp[-1]))
    boot = cf.pooled_slopes(xs, ys, lb, sp, CFG["boot"], SEED)
    return interval(float(np.mean(est)), boot) | {
        "per_screen": dict(zip(names, est, strict=True))
    }


def closeness(s) -> np.ndarray:
    """Mean over the primary's five random-fold repeats of the largest similarity to a training gene."""
    sim, acc = pv.similarity(s["full"]), []
    for r in range(CFG["repeats"]):
        f, c = fold_random(s, r), np.zeros(len(s["y"]))
        for k in np.unique(f):
            te, tr = np.flatnonzero(f == k), np.flatnonzero(f != k)
            c[te] = sim[np.ix_(te, tr)].max(axis=1)
        acc.append(c)
    return np.mean(acc, axis=0)


def save(ctx, item: str, screen: str, **arrays) -> None:
    ctx.setdefault("npz", {}).setdefault(item, {}).setdefault(screen, {}).update(arrays)


def get(ctx, key: str):
    """A lazily made input of the context (complexes, ancestors, redate)."""
    if key not in ctx:
        ctx[key] = ctx["make"][key]()
    return ctx[key]


# --- the items, in the order of the plan --------------------------------------------------------------
def i_from_primary(ctx) -> dict:
    """Item 1: from the primary per-gene results, without new predictions."""
    S, names, scored, labs = view(ctx)
    per, status, prim = ctx["per"], ctx["status"], ctx["primary"]
    rq2 = [n for n in names if n in status["rq2_screens"]]
    d1 = {
        n: per[n]["b_cd"][scored[n]] - 0.5 * per[n]["b_rnd"][scored[n]] for n in names
    }
    bf = {n: per[n]["b_full"][scored[n]] for n in names}
    d3 = {n: per[n]["d3"][scored[n]] for n in names}
    # the primary's pooled estimates, recomputed from its per-gene arrays (a check of the plumbing)
    est4 = theta4_of(ctx, names, design(ctx))
    out: dict = {"check_against_primary": {
        "theta1": [float(np.mean([d1[n].mean() for n in names])), prim["RQ1"]["estimate"]],
        "B": [float(np.mean([bf[n].mean() for n in names])), prim["B"]["estimate"]],
        "theta4": [est4["estimate"], prim["RQ4"]["estimate"]]}}  # fmt: skip
    out["check_against_primary"]["all_match"] = all(abs(a - b) < 1e-5 for a, b in out["check_against_primary"].values())  # fmt: skip
    out["theta2_by_date_group"] = {g: cf.equivalence("RQ2", ns, per, scored, labs, False)
                                   for g in cf.GROUPS if (ns := [n for n in rq2 if cf.GROUP[n] == g])}  # fmt: skip
    late = {n: per[n]["lost_RQ2"][scored[n]] for n in rq2}
    out["U_among_genes_with_a_late_pair"] = pool({n: per[n]["U"][scored[n]][late[n]] for n in rq2}, rq2,
                                                 {n: labs[n][late[n]] for n in rq2}) | {"genes": {n: int(late[n].sum()) for n in rq2}}  # fmt: skip
    out["retained_share_rq1"] = {}
    for n in names:
        cd, rn = per[n]["b_cd"][scored[n]], per[n]["b_rnd"][scored[n]]
        bc, br = (pv.cluster_means(v, labs[n], CFG["boot"], SEED) for v in (cd, rn))
        out["retained_share_rq1"][n] = {"estimate": float(cd.mean() / rn.mean()), "ci95": cf.percentile(bc / br, 0.95),
                                        "r0": status.get("r0", {}).get(n)}  # fmt: skip
    close = {s["name"]: closeness(s) for s in S}
    xpre = {
        s["name"]: np.log2(1 + np.array([len(e) for e in s["early"]], float)) for s in S
    }
    out["RQ4"] = {"registered_recomputed": est4,
                  "unadjusted": theta4_of(ctx, names, lambda s, n: np.column_stack([np.ones(len(s["y"])), per[n]["x"]])),
                  "adjusted_also_for_closeness": theta4_of(ctx, names, design(ctx, extra=close)),
                  "x_counted_in_pre_screen_release": theta4_of(ctx, names, design(ctx, x=xpre))}  # fmt: skip
    rel_raw = {
        s["name"]: sc.pseudobulk_reliability(s["y"], s["cells"], s["keep"]) for s in S
    }
    medians = {n: float(np.median(r)) for n, r in rel_raw.items()}
    worst = min(medians, key=medians.get)
    rest = [n for n in names if n != worst]
    out["without_least_reliable_screen"] = {
        "screen_left_out": worst, "median_reliability": medians,
        "theta1": pool(d1, rest, labs), "B": pool(bf, rest, labs),
        "theta2": cf.equivalence("RQ2", [n for n in rq2 if n != worst], per, scored, labs, False),
        "theta3": cf.equivalence("RQ3", rest, per, scored, labs, False),
        "theta4": theta4_of(ctx, rest, design(ctx))}  # fmt: skip
    rel = {n: np.clip(r, 0.1, 1.0)[scored[n]] for n, r in rel_raw.items()}
    p3 = float(primary_placebos(ctx, "RQ3", names).mean())
    out["reliability_weighted"], out["attenuation_corrected"] = {}, {}
    for key, d in (("theta1", d1), ("theta3", d3), ("B", bf)):
        lb = [labs[n] for n in names]
        out["reliability_weighted"][key] = interval(*pooled_weighted([d[n] for n in names], [rel[n] for n in names], lb, CFG["boot"]))  # fmt: skip
        out["attenuation_corrected"][key] = interval(
            *cf.pooled([d[n] / np.sqrt(rel[n]) for n in names], lb)
        )
    for key in ("reliability_weighted", "attenuation_corrected"):
        out[key]["theta3"]["minus_primary_placebo_mean"] = (
            out[key]["theta3"]["estimate"] - p3
        )
    out["reliability_clipped_quartiles"] = {
        n: cf.percentile(rel[n], 0.5) + [float(np.median(rel[n]))] for n in names
    }
    for s in S:
        save(
            ctx,
            "from_primary",
            s["name"],
            closeness=close[s["name"]],
            reliability=np.clip(rel_raw[s["name"]], 0.1, 1.0),
        )
    return out


def i_corum(ctx) -> dict:
    """Item 2: RQ1 with folds that hold out whole CORUM complexes (inference by GO cluster)."""
    S, names, scored, labs = view(ctx)
    comp, acc, info = get(ctx, "complexes"), {}, {}
    in_any = set().union(*comp)
    for s in S:
        n = s["name"]
        units, sim, perms = (
            complex_units(s["nodes"], comp),
            pv.similarity(s["full"]),
            perms_of(s),
        )
        cd_b, rn_b = [], []
        for r in range(CFG["repeats_rq1"]):
            cd, rnd = folds_rq1(s, r, units, stream=2800)
            cd_b.append(pv.benefit(sim, s["y"], s["keep"], cd, perms, TOP_K, MIN_J))
            rn_b.append(pv.benefit(sim, s["y"], s["keep"], rnd, perms, TOP_K, MIN_J))
            check()
        acc[n] = {"b_cd": np.mean(cd_b, axis=0), "b_rnd": np.mean(rn_b, axis=0)}
        size = np.bincount(units)
        info[n] = {"genes": len(units), "genes_in_a_complex": int(sum(g in in_any for g in s["nodes"])),
                   "units": len(size), "largest_unit": int(size.max())}  # fmt: skip
        save(ctx, "corum", n, **acc[n], units=units)
        log(f"corum {n} done")
    per = ctx["per"]
    d = {n: (acc[n]["b_cd"] - 0.5 * acc[n]["b_rnd"])[scored[n]] for n in names}
    go = {
        n: per[n]["b_cd"][scored[n]] - 0.5 * per[n]["b_rnd"][scored[n]] for n in names
    }
    return {"complexes": len(comp), "per_screen": info, "theta1": pool(d, names, labs),
            "retained_share": pool_ratio({n: acc[n]["b_cd"][scored[n]] for n in names}, {n: acc[n]["b_rnd"][scored[n]] for n in names}, names, labs),
            "minus_theta1_of_go_clusters": pool({n: d[n] - go[n] for n in names}, names, labs)}  # fmt: skip


def i_rq3_controls(ctx) -> dict:
    """Item 3: RQ3 against other controls, on the primary's random folds and null priors."""
    S, names, scored, labs = view(ctx)
    per, acc, fb = ctx["per"], {}, {}
    for s in S:
        n, si, perms = s["name"], s["si"], perms_of(s)
        lost = [len(a) - len(b) for a, b in zip(s["full"], s["no_pheno"], strict=True)]
        graphs = [
            cf.placebo_graphs(s, "RQ3", keys)[0]
            for keys in ctx["uni"]["rq3_keys"][: CFG["placebo_graphs"]]
        ]
        a = {"same_aspect": [], "unmatched": [], "block_placebos": []}
        fallbacks: list = []
        for r in range(CFG["repeats"]):
            fold = fold_random(s, r)
            rng = np.random.default_rng([SEED, 40 + si, 1600 + r])
            a["same_aspect"].append(np.mean([bene(s, remove_matched_aspect(s["full"], s["no_pheno"], rng, s["aspect"], fallbacks), fold, perms)
                                             for _ in range(CFG["draws"])], axis=0))  # fmt: skip
            rng = np.random.default_rng([SEED, 40 + si, 1700 + r])
            a["unmatched"].append(np.mean([bene(s, pv.remove_other(s["full"], s["no_pheno"], lost, rng), fold, perms)
                                           for _ in range(CFG["draws"])], axis=0))  # fmt: skip
            a["block_placebos"].append(
                np.mean([bene(s, g, fold, perms) for g in graphs], axis=0)
            )
            check()
        acc[n] = {k: per[n]["b_no_pheno"] - np.mean(v, axis=0) for k, v in a.items()}
        fb[n] = len(fallbacks)
        save(ctx, "rq3_controls", n, **acc[n])
        log(f"rq3_controls {n} done")
    out = {k: contrast(ctx, {n: acc[n][k][scored[n]] for n in names}, names, None if k == "block_placebos" else "RQ3")
           for k in ("same_aspect", "unmatched", "block_placebos")}  # fmt: skip
    out["same_aspect"]["substitutes_of_another_aspect"] = fb
    out["primary"] = contrast(
        ctx, {n: per[n]["d3"][scored[n]] for n in names}, names, "RQ3"
    )
    return out


def i_rq2_versions(ctx) -> dict:
    """Item 4: versions of the registered RQ2 test on the screens of the pooled RQ2 estimate."""
    S, names, scored, labs = view(ctx)
    per, rq2 = ctx["per"], [n for n in names if n in ctx["status"]["rq2_screens"]]
    Sd, acc, info = (
        {s["name"]: s for s in S},
        {n: {} for n in rq2},
        {n: {} for n in rq2},
    )

    def rq2_test(s, gr, stream, base=False):
        be, bb, d = [], [], []
        for r in range(CFG["repeats"]):
            fold, rng = fold_random(s, r), np.random.default_rng(
                [SEED, 40 + s["si"], stream + r]
            )
            b = bene(s, gr["early"], fold, s["perms"])
            c = np.mean([bene(s, gt.rq2_control(gr, rng), fold, s["perms"]) for _ in range(CFG["draws"])], axis=0)  # fmt: skip
            be.append(b)
            d.append(b - c)
            if base:
                bb.append(bene(s, gr["base"], fold, s["perms"]))
            check()
        return (
            np.mean(be, axis=0),
            np.mean(d, axis=0),
            (np.mean(bb, axis=0) if base else None),
        )

    for n in rq2:
        s, grp = Sd[n], cf.GROUP[n]
        s["perms"] = perms_of(s)
        c = []
        for r in range(CFG["repeats"]):
            fold, rng = fold_random(s, r), np.random.default_rng(
                [SEED, 40 + s["si"], 1800 + r]
            )
            c.append(np.mean([bene(s, pv.remove_matched(s["base"], s["early"], rng), fold, s["perms"]) for _ in range(CFG["draws"])], axis=0))  # fmt: skip
            check()
        acc[n]["matched_removal"] = per[n]["b_early"] - np.mean(c, axis=0)
        gr = rq2_graphs(without_references(s["flagged"], ctx["own"][grp]))
        info[n]["own_papers_pairs_removed"] = int(sum(len(a) - len(b) for a, b in zip(s["base"], gr["base"], strict=True)))  # fmt: skip
        info[n]["own_papers_early_pairs_removed"] = int(sum(len(a) - len(b) for a, b in zip(s["early"], gr["early"], strict=True)))  # fmt: skip
        be, acc[n]["own_papers_removed"], bb = rq2_test(s, gr, 1900, base=True)
        acc[n]["U_own_papers_removed"] = be - bb
        if grp == "nadig":
            gr = rq2_graphs(get(ctx, "redate")(s)["flagged"])
            assert (
                gr["base"] == s["base"]
            ), "the base graph does not depend on the dating"
            info[n]["early_pairs_2021"] = int(sum(len(e) for e in gr["early"]))
            info[n]["early_pairs_registered"] = int(sum(len(e) for e in s["early"]))
            be, acc[n]["dated_2021"], _ = rq2_test(s, gr, 2900)
            acc[n]["U_dated_2021"] = be - per[n]["b_base"]
        thr = ctx["later"][grp]
        restricted = pv.sets_where(
            s["ann"], lambda r, thr=thr: r[1] is None or r[1] < thr
        )
        eligible = pv.sets_where(s["ann"], lambda r: r[1] is not None)
        info[n]["second_dating_pairs_removed"] = int(sum(len(a) - len(b) for a, b in zip(s["full"], restricted, strict=True)))  # fmt: skip
        info[n]["second_dating_genes_losing_a_term"] = int(sum(len(a) > len(b) for a, b in zip(s["full"], restricted, strict=True)))  # fmt: skip
        d = []
        for r in range(CFG["repeats"]):
            fold, rng = fold_random(s, r), np.random.default_rng(
                [SEED, 40 + s["si"], 3000 + r]
            )
            b = bene(s, restricted, fold, s["perms"])
            d.append(b - np.mean([bene(s, pv.remove_matched(s["full"], restricted, rng, eligible), fold, s["perms"]) for _ in range(CFG["draws"])], axis=0))  # fmt: skip
            check()
        acc[n]["second_dating"] = np.mean(d, axis=0)
        save(ctx, "rq2_versions", n, **acc[n])
        log(f"rq2_versions {n} done")
    out: dict = {"per_screen": info, "thresholds": ctx["later"], "own_papers": {g: sorted(v) for g, v in ctx["own"].items()}}  # fmt: skip
    for key, q in (("matched_removal", "RQ2"), ("own_papers_removed", "RQ2"), ("U_own_papers_removed", None),
                   ("dated_2021", "RQ2"), ("U_dated_2021", None), ("second_dating", "RQ2")):  # fmt: skip
        ns = [n for n in rq2 if key in acc[n]]
        if ns:
            out[key] = contrast(ctx, {n: acc[n][key][scored[n]] for n in ns}, ns, q)
            if key == "dated_2021":
                out[key]["registered_dating_same_screens"] = contrast(ctx, {n: per[n]["d2"][scored[n]] for n in ns}, ns, "RQ2")  # fmt: skip
    out["U_registered"] = pool({n: per[n]["U"][scored[n]] for n in rq2}, rq2, labs)
    return out


def i_cluster_disjoint(ctx) -> dict:
    """Item 5: RQ2 to RQ4 under shuffled cluster-disjoint folds (five repeats, ten control draws)."""
    S, names, scored, labs = view(ctx)
    per, rq2, acc = (
        ctx["per"],
        [n for n in names if n in ctx["status"]["rq2_screens"]],
        {},
    )
    for s in S:
        n, si, perms = s["name"], s["si"], perms_of(s)
        sims = {k: pv.similarity(s[k]) for k in ("full", "early", "base", "no_pheno")}
        a: dict = {
            k: []
            for k in ("b_full", "b_early", "b_base", "b_no_pheno", "c2", "c3", "effect")
        }
        for r in range(CFG["repeats"]):
            fold = pv.shuffled_cluster_folds(
                s["labels"], N_FOLDS, np.random.default_rng([SEED, 40 + si, 2000 + r])
            )
            for k, sim in sims.items():
                a[f"b_{k}"].append(
                    pv.benefit(sim, s["y"], s["keep"], fold, perms, TOP_K, MIN_J)
                )
            rng = np.random.default_rng([SEED, 40 + si, 2100 + r])
            a["c2"].append(np.mean([bene(s, gt.rq2_control(s, rng), fold, perms) for _ in range(CFG["draws"])], axis=0))  # fmt: skip
            rng = np.random.default_rng([SEED, 40 + si, 2200 + r])
            a["c3"].append(np.mean([bene(s, pv.remove_matched(s["full"], s["no_pheno"], rng), fold, perms) for _ in range(CFG["draws"])], axis=0))  # fmt: skip
            a["effect"].append(cf.effect_size(s["y"], s["keep"], fold))
            check()
        m = {k: np.mean(v, axis=0) for k, v in a.items()}
        acc[n] = m | {"d2": m["b_early"] - m["c2"], "U": m["b_early"] - m["b_base"], "d3": m["b_no_pheno"] - m["c3"]}  # fmt: skip
        save(ctx, "cluster_disjoint", n, **acc[n])
        log(f"cluster_disjoint {n} done")

    def v(k, ns):
        return {n: acc[n][k][scored[n]] for n in ns}

    cd_design = design(
        {"per": {n: per[n] | {"effect": acc[n]["effect"]} for n in names}}
    )
    return {"B": pool(v("b_full", names), names, labs),
            "theta2": contrast(ctx, v("d2", rq2), rq2, "RQ2"), "U": pool(v("U", rq2), rq2, labs),
            "theta3": contrast(ctx, v("d3", names), names, "RQ3"),
            "theta4": theta4_of(ctx, names, cd_design, b={n: acc[n]["b_full"] for n in names}),
            "minus_random_folds": {"B": pool({n: (acc[n]["b_full"] - per[n]["b_full"])[scored[n]] for n in names}, names, labs),
                                   "theta2": pool({n: (acc[n]["d2"] - per[n]["d2"])[scored[n]] for n in rq2}, rq2, labs),
                                   "theta3": pool({n: (acc[n]["d3"] - per[n]["d3"])[scored[n]] for n in names}, names, labs)}}  # fmt: skip


def i_thinning(ctx) -> dict:
    """Item 6: held-out genes thinned to 1 to 32 terms, against the full sets, thresholds 0.1 and 0."""
    S, names, scored, labs = view(ctx)
    acc: dict = {}
    for s in S:
        n, si, perms = s["name"], s["si"], perms_of(s)
        sim = pv.similarity(s["full"])
        for tau in (MIN_J, 0.0):
            full_b, full_fb = [], []
            thin_b: dict = {L: [] for L in LEVELS}
            thin_fb: dict = {L: [] for L in LEVELS}
            for r in range(CFG["thin_repeats"]):
                fold = fold_random(s, r)
                full_b.append(
                    pv.benefit(sim, s["y"], s["keep"], fold, perms, TOP_K, tau)
                )
                full_fb.append(fallback(sim, fold, tau))
                for L in LEVELS:
                    b, fb = thinned_benefit(s["full"], s["y"], s["keep"], fold, perms, L, tau, (SEED, 40 + si, 2300 + r, L, round(100 * tau)))  # fmt: skip
                    thin_b[L].append(b)
                    thin_fb[L].append(fb)
                    check()
            acc[(n, tau)] = {"full": np.mean(full_b, axis=0), "full_fallback": np.mean(full_fb, axis=0),
                             **{f"thin_{L}": np.mean(thin_b[L], axis=0) for L in LEVELS},
                             **{f"fallback_{L}": np.mean(thin_fb[L], axis=0) for L in LEVELS}}  # fmt: skip
            save(ctx, "thinning", f"{n}_tau{tau:g}", **acc[(n, tau)])
            log(f"thinning {n} tau={tau:g} done")
    out: dict = {}
    terms = {s["name"]: np.array([len(a) for a in s["full"]]) for s in S}
    for tau in (MIN_J, 0.0):
        row: dict = {
            "fallback_full_sets": {
                n: float(acc[(n, tau)]["full_fallback"][scored[n]].sum()) for n in names
            }
        }
        for L in LEVELS:
            m = {n: scored[n] & (terms[n] > L) for n in names}
            ns = [n for n in names if m[n].any()]
            if not ns:
                row[str(L)] = {"genes_compared": {}}
                continue
            d = {
                n: (acc[(n, tau)][f"thin_{L}"] - acc[(n, tau)]["full"])[m[n]]
                for n in ns
            }
            row[str(L)] = pool(d, ns, {n: ctx["screens"][names.index(n)]["labels"][m[n]] for n in ns}) | {
                "genes_compared": {n: int(m[n].sum()) for n in ns},
                "fallback_thinned": {n: float(acc[(n, tau)][f"fallback_{L}"][scored[n]].sum()) for n in names}}  # fmt: skip
        out[f"tau={tau:g}"] = row
    return out


def setting_run(ctx, sets_of, k: int, tau: float, stream: int, kind: str = "na", metrics: bool = False,
                n_rq1: int | None = None, n_draws: int | None = None, n_null: int | None = None) -> dict:  # fmt: skip
    """B and theta_4 from the first random-fold repeat, theta_1 from the first RQ1 repeats, theta_3 from
    the first random-fold repeat with its matched removals; per screen and metric."""
    acc: dict = {}
    for s in ctx["screens"]:
        n, si = s["name"], s["si"]
        perms = perms_of(s)[: (n_null or CFG["null"])]
        full, nop = sets_of(s)
        prior = prior_of(kind, full)
        f0 = fold_random(s, 0)
        b0 = benefit_with(kind, prior, s["y"], s["keep"], f0, perms, metrics, k, tau)
        cd_b, rn_b = [], []
        for r in range(n_rq1 or CFG["theta1_repeats"]):
            cd, rnd = folds_rq1(s, r)
            cd_b.append(
                benefit_with(kind, prior, s["y"], s["keep"], cd, perms, metrics, k, tau)
            )
            rn_b.append(
                benefit_with(
                    kind, prior, s["y"], s["keep"], rnd, perms, metrics, k, tau
                )
            )
            check()
        rng = np.random.default_rng([SEED, 40 + si, stream])
        bnp = benefit_with(
            kind, prior_of(kind, nop), s["y"], s["keep"], f0, perms, metrics, k, tau
        )
        ctrl = []
        for _ in range(n_draws or CFG["draws"]):
            ctrl.append(benefit_with(kind, prior_of(kind, pv.remove_matched(full, nop, rng)), s["y"], s["keep"], f0, perms, metrics, k, tau))  # fmt: skip
            check()
        acc[n] = {m: {"b": b0[m], "d1": np.mean([x[m] for x in cd_b], axis=0) - 0.5 * np.mean([x[m] for x in rn_b], axis=0),
                      "d3": bnp[m] - np.mean([x[m] for x in ctrl], axis=0)} for m in b0}  # fmt: skip
        log(f"setting stream {stream} {n} done")
    return acc


def summarise_setting(ctx, acc: dict, metric: str = "pspec") -> dict:
    S, names, scored, labs = view(ctx)

    def v(key):
        return {n: acc[n][metric][key][scored[n]] for n in names}

    return {"B": pool(v("b"), names, labs),
            "theta4": theta4_of(ctx, names, design(ctx), b={n: acc[n][metric]["b"] for n in names}),
            "theta1": pool(v("d1"), names, labs),
            "theta3": contrast(ctx, v("d3"), names, "RQ3" if metric == "pspec" else None)}  # fmt: skip


def i_settings(ctx) -> dict:
    """Item 7: other k, other thresholds, and terms propagated to their ancestors."""
    parents, alt = get(ctx, "ancestors")
    out: dict = {}
    for idx, (what, val) in enumerate(SETTINGS):
        k, tau = (val if what == "k" else TOP_K), (val if what == "tau" else MIN_J)

        def sets_of(s, what=what):
            if what == "propagated":
                return propagate(s["full"], parents, alt), propagate(
                    s["no_pheno"], parents, alt
                )
            return s["full"], s["no_pheno"]

        key = "propagated" if what == "propagated" else f"{what}={val:g}"
        acc = setting_run(ctx, sets_of, k, tau, 2400 + idx)
        out[key] = summarise_setting(ctx, acc) | {"k": k, "threshold": tau}
        for n, a in acc.items():
            save(ctx, "settings", f"{key}_{n}", **a["pspec"])
        log(f"settings {key} done")
    return out


def i_metrics(ctx) -> dict:
    """Item 8: B, theta_4, theta_1 and theta_3 under three other metrics, at the settings of item 7."""
    acc = setting_run(
        ctx, lambda s: (s["full"], s["no_pheno"]), TOP_K, MIN_J, 2500, metrics=True
    )
    for n, a in acc.items():
        save(
            ctx,
            "metrics",
            n,
            **{f"{m}_{k}": v for m, x in a.items() for k, v in x.items()},
        )
    return {
        m: summarise_setting(ctx, acc, m)
        for m in ("pspec", "top20", "component_removed", "retrieval")
    }


def i_predictors(ctx) -> dict:
    """Item 9: P1 (kernel ridge on the Jaccard kernel) and P2 (ridge on the spectral embedding)."""
    out: dict = {}
    for kind, stream in (("kr", 2600), ("p2", 2700)):
        acc = setting_run(ctx, lambda s: (s["full"], s["no_pheno"]), TOP_K, MIN_J, stream, kind=kind,
                          n_rq1=CFG["pred_rq1_repeats"], n_draws=CFG["pred_draws"], n_null=CFG["p_null"])  # fmt: skip
        out["P1" if kind == "kr" else "P2"] = summarise_setting(ctx, acc)
        for n, a in acc.items():
            save(ctx, "predictors", f"{kind}_{n}", **a["pspec"])
        log(f"predictors {kind} done")
    return out


def i_pc8_screens(ctx) -> dict:
    """Item 10: PC8's plantings at each screen's own size, from its own responses."""
    import positive_controls as pc

    S, names, scored, labs = view(ctx)
    per, out = ctx["per"], {}
    for s in S:
        n, si, y = s["name"], s["si"], s["y"]
        similar, margin = pc.response_similar(y), DELTA * float(
            per[n]["b_full"][scored[n]].mean()
        )
        out[n] = {"margin": margin}
        for qi, q in enumerate(("RQ2", "RQ3")):
            if q == "RQ2" and n not in ctx["status"]["rq2_screens"]:
                continue
            if q == "RQ2":
                base, full = s["early"], s["base"]

                def control(late, rng, s=s):
                    return gt.minus(
                        late,
                        pv.block_matched(
                            gt.planted_blocks(s["early"], late), s["cand"], late, rng
                        ),
                    )

            else:
                base, full = s["no_pheno"], s["full"]

                def control(late, rng, s=s):
                    return pv.remove_matched(late, s["no_pheno"], rng)

            pairs = int(sum(len(a) - len(b) for a, b in zip(full, base, strict=True)))
            bias = float(per[n][f"placebo_{q}"].mean())
            row: dict = {"pairs": pairs, "primary_placebo_mean": bias}
            for kind, ms in pc.KINDS8.items():
                for m in ms:
                    est = []
                    for rep in range(CFG["pc8_reps"]):
                        rng = np.random.default_rng(
                            [SEED, 3100 + qi, si, m, int(kind == "new"), rep]
                        )
                        late = (pc.planted(base, similar, pc.matched_fraction(pairs, m, len(base)), m, rng) if kind == "new"
                                else pc.planted_copies(base, similar, pc.copied_genes(pairs, m, len(base)), m, rng))  # fmt: skip
                        rng = np.random.default_rng(
                            [SEED, 3200 + qi, si, m, int(kind == "new"), rep]
                        )
                        fold = cf.equal_folds(len(y), rng)
                        perms = gt.null_perms(
                            s["full"],
                            cf.PLACEBO_NULL,
                            (SEED, 3300 + qi, si, m, int(kind == "new"), rep),
                        )
                        ctrl = np.mean([bene(s, control(late, rng), fold, perms) for _ in range(CFG["draws"])], axis=0)  # fmt: skip
                        d = bene(s, base, fold, perms) - ctrl
                        est.append(float(d[scored[n]].mean()) - bias)
                        check()
                    mean = float(np.mean(est))
                    row[f"{kind}:{m}"] = {"replicates": est, "mean_planted_minus_placebo_mean": mean,
                                          "share_of_margin": mean / margin, "beyond_margin": abs(mean) > margin}  # fmt: skip
            out[n][q] = row
            log(f"pc8 {n} {q} done")
    return out


def i_rq5(ctx) -> dict:
    """Item 11: skill of the neighbour average, P1, P2 and the mean predictor, standard and restricted."""
    S, names, scored, labs = view(ctx)
    acc: dict = {}
    for s in S:
        n = s["name"]
        evals = {"standard": (s["full"], fold_random(s, 0)),
                 "restricted": (early_without_phenotype(s["flagged"]), folds_rq1(s, 0)[0])}  # fmt: skip
        for ev, (sets, fold) in evals.items():
            for kind in ("na", "kr", "p2", "mean"):
                prior = prior_of(kind, sets) if kind != "mean" else None
                acc[(n, ev, kind)] = skill_with(
                    predictor(kind, prior, s["y"]), s["y"], s["keep"], fold
                )["pspec"]
                check()
            save(
                ctx,
                "rq5",
                f"{n}_{ev}",
                **{k: acc[(n, ev, k)] for k in ("na", "kr", "p2", "mean")},
            )
        log(f"rq5 {n} done")
    out: dict = {}
    for ev in ("standard", "restricted"):
        row = {kind: pool({n: acc[(n, ev, kind)][scored[n]] for n in names}, names, labs) for kind in ("na", "kr", "p2", "mean")}  # fmt: skip
        row["minus_neighbour_average"] = {kind: pool({n: (acc[(n, ev, kind)] - acc[(n, ev, "na")])[scored[n]] for n in names}, names, labs)
                                          for kind in ("kr", "p2", "mean")}  # fmt: skip
        row["order"] = sorted(
            ("na", "kr", "p2", "mean"), key=lambda k, row=row: -row[k]["estimate"]
        )
        out[ev] = row
    return out


FUNCS = {"from_primary": i_from_primary, "corum": i_corum, "rq3_controls": i_rq3_controls,
         "rq2_versions": i_rq2_versions, "cluster_disjoint": i_cluster_disjoint, "thinning": i_thinning,
         "settings": i_settings, "metrics": i_metrics, "predictors": i_predictors,
         "pc8_screens": i_pc8_screens, "rq5": i_rq5}  # fmt: skip


# --- inputs ------------------------------------------------------------------------------------------
def pinned(path: Path) -> Path:
    """Hard rule 8: a raw file is used only with its pinned SHA-256."""
    want = dict(reversed(line.split(maxsplit=1)) for line in Path("data/checksums.sha256").read_text().splitlines() if line.strip())  # fmt: skip
    if want.get(str(path)) != hashlib.sha256(path.read_bytes()).hexdigest():
        sys.exit(f"{path} does not match its pinned checksum: stopped")
    return path


def read_complexes(path: Path = CORUM) -> list[set[str]]:
    """The subunits (gene names) of each human complex of CORUM 5.3."""
    out = []
    with open(pinned(path), newline="") as f:
        rows = csv.reader(f, delimiter="\t", quoting=csv.QUOTE_NONE)
        head = next(rows)
        org, sub = head.index("organism"), head.index("subunits_gene_name")
        for r in rows:
            if len(r) > sub and r[org] == "Human":
                genes = {g.strip() for g in r[sub].split(";")} - {"", "None"}
                if genes:
                    out.append(genes)
    return out


def _derive_keeping(derive):
    """cf.derive, also keeping each screen's rows with their late flags and the term aspects."""
    if getattr(derive, "keeps_flagged", False):
        return derive

    def wrapped(name, si, nodes, grp, ann_u, index_u, aspect):
        out = derive(name, si, nodes, grp, ann_u, index_u, aspect)
        out["flagged"] = [grp["flagged"][grp["index"][x]] for x in nodes]
        out["aspect"] = aspect
        return out

    wrapped.keeps_flagged = True
    return wrapped


def real_context() -> dict:
    """The confirmatory screens, the gates' decisions and the primary's per-gene results."""
    cf.require_step2()
    if (
        hashlib.sha256((cf.OUT / "primary.json").read_bytes()).hexdigest()
        != PRIMARY_SHA
    ):
        sys.exit("primary.json is not the logged output of the primary run: stopped")
    cf.derive = _derive_keeping(cf.derive)
    screens, uni = cf.load_real()
    per = {}
    for s in screens:
        with np.load(cf.OUT / f"primary_{s['name']}.npz") as z:
            per[s["name"]] = {k: z[k] for k in z.files}
        if list(per[s["name"]]["genes"]) != list(s["nodes"]):
            sys.exit(f"{s['name']}: the primary's genes differ: stopped")
    obo = gt.OBO
    return {"screens": screens, "uni": uni, "status": cf.gate_status(), "per": per,
            "primary": json.loads((cf.OUT / "primary.json").read_text()), "own": OWN, "later": LATER,
            "make": {"complexes": read_complexes, "ancestors": lambda: read_ancestors(pinned(obo).read_text().splitlines()),
                     "redate": lambda: (lambda s: gt.graphs(s["nodes"], "replogle"))}}  # fmt: skip


TINY = {"repeats": 2, "repeats_rq1": 2, "draws": 2, "null": 2, "p_null": 2, "thin_repeats": 1, "pc8_reps": 1,
        "boot": 200, "theta1_repeats": 1, "pred_rq1_repeats": 1, "pred_draws": 1, "placebo_graphs": 2, "deadline": None}  # fmt: skip


def synthetic_context(seed: int = SEED) -> dict:
    """The primary on a small synthetic world (confirmatory.synthetic_world) at tiny settings, with
    random complexes, an earlier dating, and own papers and a later threshold in its numbering.
    """
    CFG.update(TINY)
    for k, v in {"REPEATS_RQ1": 2, "REPEATS": 2, "N_MATCHED": 2, "N_NULL": 2, "N_PLACEBOS": 3,
                 "PLACEBO_DRAWS": 2, "PLACEBO_NULL": 2, "B": 200}.items():  # fmt: skip
        setattr(cf, k, v)
    cf.derive = _derive_keeping(cf.derive)
    screens, uni, status = cf.synthetic_world(
        n_union=120, n_screen=70, p=30, n_terms=90, n_papers=120, seed=seed
    )
    per = {s["name"]: cf.run_screen(s, uni, status, time.time()) for s in screens}
    rng = np.random.default_rng([seed, 31])
    union = sorted(set().union(*(s["nodes"] for s in screens)))
    complexes = [
        set(rng.choice(union, size=int(rng.integers(2, 8)), replace=False))
        for _ in range(20)
    ]

    def redate(s):
        r = np.random.default_rng([seed, 32, s["si"]])
        flagged = [{t: [(c, k, late or bool(r.random() < 0.3)) for c, k, late in rs] for t, rs in d.items()} for d in s["flagged"]]  # fmt: skip
        return {"flagged": flagged}

    obo = ["[Term]", "id: GO:0000000"] + [x for j in range(1, 90) for x in ("[Term]", f"id: GO:{j:07d}", f"is_a: GO:{(j - 1) // 3:07d}")]  # fmt: skip
    return {"screens": screens, "uni": uni, "status": status, "per": per, "primary": cf.summarise(screens, per, status),
            "own": {"replogle": {"PMID:10007"}, "nadig": {"PMID:10011", "PMID:10012"}}, "later": {"replogle": 10_090, "nadig": 10_100},
            "make": {"complexes": lambda: complexes, "ancestors": lambda: read_ancestors(obo), "redate": lambda: redate}}  # fmt: skip


# --- the run -------------------------------------------------------------------------------------------
def run(ctx, items, out: Path = OUT) -> None:
    """Each item in order, skipped if its JSON exists; a cut item is written as cut; an item that fails
    writes <item>.error.txt and no JSON, so that a later run tries it again."""
    out.mkdir(parents=True, exist_ok=True)
    for name in items:
        path = out / f"{name}.json"
        if path.exists():
            log(f"{name}: already done")
            continue
        t0 = time.time()
        log(f"{name}: start")
        try:
            check()
            res = FUNCS[name](ctx) | {"cut": False}
        except Cut:
            res = {
                "cut": True,
                "reason": "still running at the plan's deadline (22:00 +06, 12 December 2026)",
            }
        except Exception as e:  # noqa: BLE001 - recorded, and the other items go on
            (out / f"{name}.error.txt").write_text(repr(e) + "\n")
            log(f"{name}: failed: {e!r}")
            ctx.pop("npz", None)
            continue
        res |= {
            "seconds": round(time.time() - t0),
            "settings": {k: v for k, v in CFG.items() if k != "deadline"},
        }
        for screen, arrays in ctx.pop("npz", {}).get(name, {}).items():
            np.savez_compressed(out / f"{name}_{screen}.npz", **arrays)
        path.write_text(json.dumps(cf.jsonable(res), indent=1, sort_keys=True) + "\n")
        log(f"{name}: written ({res['seconds']} s, cut: {res['cut']})")


if __name__ == "__main__":
    mode, *chosen = sys.argv[1:]
    unknown = set(chosen) - set(ITEMS)
    if unknown:
        sys.exit(f"unknown items {sorted(unknown)}")
    items = [i for i in ITEMS if i in chosen] if chosen else list(ITEMS)
    if mode == "real":
        run(real_context(), items)
    elif mode == "synthetic":
        run(synthetic_context(), items, OUT / "synthetic")
    else:
        sys.exit(f"unknown mode {mode}")
