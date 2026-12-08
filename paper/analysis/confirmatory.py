"""Confirmatory analysis of the provenance study: RQ1 to RQ4 on the four confirmatory screens
(paper/03_methodology.md, sections 3.4 to 3.8; registered in step 1, v1.2.0,
10.5281/zenodo.24967590).

Per screen: ten null priors, the folds, the per-gene benefits and contrasts of the four questions,
and the block placebos of the RQ2 and RQ3 contrasts, with the same papers flagged in every screen that
shares a restriction (drawn on the union of those screens' genes). Pooled over the screens with equal
weights and one cluster bootstrap of the union of their genes; decided by the simultaneous intervals
of section 3.8 for the questions that the gates keep in the family (paper/analysis/gates/*.json).

This file is hashed in the addendum (step 2) and is not run on a confirmatory outcome before the
addendum is deposited. Until then it runs on synthetic data only, twice with identical output
(section 3.15), and times itself at the real sizes on synthetic responses:
  PYTHONPATH=src:paper/analysis .venv/bin/python paper/analysis/confirmatory.py synthetic
  PYTHONPATH=src:paper/analysis .venv/bin/python paper/analysis/confirmatory.py smoke
After the addendum, on the Mac from the repo root:
  PYTHONPATH=src:paper/analysis caffeinate -i .venv/bin/python paper/analysis/confirmatory.py primary
Writes paper/analysis/results/<mode>.json and <mode>_<screen>.npz (per-gene quantities).
Tests: tests/test_confirmatory.py.
"""

import gzip
import hashlib
import json
import math
import sys
import time
from collections import Counter
from pathlib import Path

import gates as gt
import numpy as np
import pandas as pd
import provenance as pv
from graph_premise import ASPECTS, CUT, GAF, MIN_J, PHENOTYPE, TOP_K
from scipy.stats import t as student_t

SCREENS, GROUP, GROUPS = gt.SCREENS, gt.GROUP, ("replogle", "nadig")
SEED, N_FOLDS, N_NULL, B = gt.SEED, gt.N_FOLDS, gt.N_NULL, gt.B
REPEATS, REPEATS_RQ1, N_MATCHED = gt.REPEATS, gt.REPEATS_RQ1, gt.N_MATCHED
# 20 block placebos per contrast (section 3.8 allows 50 if affordable): PC8 at gate G3 decided with
# 20, and the analysis decides with the same interval as its controls (fixed in the addendum).
N_PLACEBOS = 20
PLACEBO_DRAWS, PLACEBO_NULL, DELTA = gt.PLACEBO_DRAWS, gt.PLACEBO_NULL, gt.DELTA
LEVEL = pv.FAMILY_LEVEL  # 98.75%: four questions share 5% (section 3.8)
OUT = Path("paper/analysis/results")
STEP2_TAG = "v1.2.1"  # the release of the addendum (step 2); no confirmatory outcome is read before it
STEP2_HASHES = Path("paper/analysis/gates/HASHES_step2.sha256")


# --- small pure functions (tests/test_confirmatory.py) -----------------------------------
def equal_folds(n: int, rng) -> np.ndarray:
    """Random folds of equal sizes (RQ2 to RQ4, section 3.7)."""
    return pv.random_folds(np.bincount(np.arange(n) % N_FOLDS, minlength=N_FOLDS), rng)


def no_neighbour(s: np.ndarray, folds: np.ndarray, tau: float = MIN_J) -> np.ndarray:
    """Genes with no training gene at similarity tau or more when their fold is held out."""
    out = np.zeros(len(folds), bool)
    for f in np.unique(folds):
        test, train = np.flatnonzero(folds == f), np.flatnonzero(folds != f)
        out[test] = ~(s[np.ix_(test, train)] >= tau).any(axis=1)
    return out


def effect_size(y: np.ndarray, keep: np.ndarray, folds: np.ndarray) -> np.ndarray:
    """Norm of y_i - mu_i over the measured genes other than the target (RQ4's covariate)."""
    out = np.empty(len(y))
    for f in np.unique(folds):
        test, train = np.flatnonzero(folds == f), np.flatnonzero(folds != f)
        r = (y[test] - y[train].mean(axis=0)) * keep[test]
        out[test] = np.sqrt((r**2).sum(axis=1))
    return out


def term_aspects(path: Path) -> dict[str, str]:
    """GO term -> aspect (P, F, C) from the aspect column of a GAF."""
    from deltaaudit.data.go_graph import ASPECT, GO_ID

    out: dict[str, str] = {}
    with gzip.open(path, "rt") as f:
        for line in f:
            if line.startswith("!"):
                continue
            r = line.rstrip("\n").split("\t")
            if len(r) > ASPECT and r[ASPECT] in ASPECTS:
                out.setdefault(r[GO_ID], r[ASPECT])
    return out


def aspect_blocks(ann: list[dict], restricted, aspect: dict) -> tuple[dict, dict]:
    """Pairs (gene, term) by paper and GO aspect (RQ3's placebos, section 3.8). Real: pairs all of
    whose rows are restricted, by their first paper (0 without one). Candidates: pairs that one paper
    alone supports and whose rows are all kept. Keys are (paper, aspect)."""
    real: dict = {}
    cand: dict = {}
    for i, d in enumerate(ann):
        for t, rs in d.items():
            flags, papers, a = (
                [restricted(r) for r in rs],
                {r[1] for r in rs},
                aspect.get(t, "?"),
            )
            if all(flags):
                p = min(x for x in papers if x is not None) if papers != {None} else 0
                real.setdefault((p, a), []).append((i, t))
            elif not any(flags) and len(papers) == 1 and None not in papers:
                cand.setdefault((next(iter(papers)), a), []).append((i, t))
    return real, cand


def aspect_placebo_keys(real: dict, cand: dict, full: pv.Sets, rng, nearest: int = 10):
    """One unused candidate paper per real block, of the same aspect, drawn among the `nearest`
    closest in shape (log number of pairs, mean log annotation frequency), as PC5's block placebo.
    Where no unused candidate of that aspect is left, the nearest of any aspect is taken (counted).
    """
    freq = Counter(t for s in full for t in s)

    def shape(pairs):
        return (
            math.log(len(pairs)),
            float(np.mean([math.log(max(freq[t], 1)) for _, t in pairs])),
        )

    keys = sorted(cand)
    table = np.array([shape(cand[k]) for k in keys]).reshape(-1, 2)
    aspects = np.array([k[1] for k in keys])
    used, chosen, other = np.zeros(len(keys), bool), [], 0
    blocks = sorted(real)
    for j in rng.permutation(len(blocks)):
        key = blocks[j]
        dist = np.abs(table - np.array(shape(real[key]))).sum(axis=1)
        dist[used] = np.inf
        same = np.where(aspects == key[1], dist, np.inf)
        if np.isfinite(same).any():
            dist = same
        else:
            other += 1
        fits = int(np.isfinite(dist).sum())
        if fits == 0:
            break
        pick = int(rng.choice(np.argsort(dist, kind="stable")[: min(nearest, fits)]))
        used[pick] = True
        chosen.append(keys[pick])
    return chosen, other


def pairs_of(cand: dict, keys) -> set:
    """A screen's candidate pairs of the given blocks (keys drawn on the union of the screens)."""
    out: set = set()
    for k in keys:
        out |= set(cand.get(k, ()))
    return out


def rq2_placebo_keys(uni: dict, rng) -> tuple[list, list]:
    """Registered RQ2 (Amendment 10), drawn on the union of a date group's genes: the early blocks of
    a placebo (block-matched to the late blocks) and, for each of its PLACEBO_DRAWS control draws, the
    other early blocks that copy the placebo's blocks."""
    keys: list = []
    pv.block_matched(uni["real"], uni["cand"], uni["base"], rng, keys_out=keys)
    fake = {k: uni["cand"][k] for k in keys}
    rest = {k: v for k, v in uni["cand"].items() if k not in fake}
    controls = []
    for _ in range(PLACEBO_DRAWS):
        ks: list = []
        pv.block_matched(fake, rest, uni["base"], rng, keys_out=ks)
        controls.append(ks)
    return keys, controls


def draw_counts(draws: np.ndarray, k: int) -> np.ndarray:
    nb = len(draws)
    mult = np.zeros((nb, k))
    np.add.at(mult, (np.repeat(np.arange(nb), draws.shape[1]), draws.ravel()), 1)
    return mult


def union_draws(labels: list[np.ndarray], n_boot: int, seed: int):
    """The draws of pv.pooled_cluster_means: union clusters indexed once, drawn once per replicate."""
    _, inv = np.unique(
        np.concatenate([np.asarray(x) for x in labels]), return_inverse=True
    )
    cuts = np.cumsum([len(x) for x in labels])[:-1]
    k = int(inv.max()) + 1
    return (
        np.split(inv, cuts),
        np.random.default_rng(seed).integers(0, k, size=(n_boot, k)),
        k,
    )


def ols(x: np.ndarray, y: np.ndarray) -> np.ndarray:
    return np.linalg.lstsq(x, y, rcond=None)[0]


def pooled_slopes(xs, ys, labels, spreads, n_boot: int, seed: int) -> np.ndarray:
    """Bootstrap of theta_4: per screen, the least-squares coefficient of column 1 times the screen's
    10th-90th percentile spread, averaged over screens; the same union draws in every screen.
    """
    labs, draws, k = union_draws(labels, n_boot, seed)
    mult, out = draw_counts(draws, k), []
    for x, y, lab, sp in zip(xs, ys, labs, spreads, strict=True):
        p = x.shape[1]
        xx, xy = np.zeros((k, p, p)), np.zeros((k, p))
        np.add.at(xx, lab, x[:, :, None] * x[:, None, :])
        np.add.at(xy, lab, x * y[:, None])
        beta = np.linalg.solve(
            np.einsum("bk,kij->bij", mult, xx), (mult @ xy)[..., None]
        )[..., 0]
        out.append(beta[:, 1] * sp)
    return np.mean(out, axis=0)


def spread(x: np.ndarray) -> float:
    lo, hi = np.quantile(x, [0.1, 0.9])
    return float(hi - lo)


def percentile(boot, level: float) -> list[float]:
    return [float(q) for q in np.quantile(boot, [(1 - level) / 2, (1 + level) / 2])]


def t_parts(
    est: float, boot, sd: float, n_placebo: int, n_clusters: int
) -> tuple[float, float]:
    """s and Satterthwaite's degrees of freedom of the t interval of section 3.8."""
    v_boot = float(np.var(np.asarray(boot, float), ddof=1))
    v_plac = float(sd) ** 2 * (1 + 1 / n_placebo)
    v = v_boot + v_plac
    df = v**2 / (v_plac**2 / (n_placebo - 1) + v_boot**2 / (n_clusters - 1))
    return math.sqrt(v), df


def tost_t_p(theta: float, b: float, theta_boot, b_boot, sd: float, n_placebo: int, k: int,
             delta: float = DELTA) -> float:  # fmt: skip
    """Equivalence p-value in the t form of section 3.8 (for the Holm comparison only)."""
    lo_est, lo_boot = theta - delta * b, np.asarray(theta_boot) - delta * np.asarray(
        b_boot
    )
    hi_est, hi_boot = theta + delta * b, np.asarray(theta_boot) + delta * np.asarray(
        b_boot
    )
    s_lo, df_lo = t_parts(lo_est, lo_boot, sd, n_placebo, k)
    s_hi, df_hi = t_parts(hi_est, hi_boot, sd, n_placebo, k)
    return float(
        max(
            student_t.cdf(lo_est / s_lo, df_lo), 1 - student_t.cdf(hi_est / s_hi, df_hi)
        )
    )


def holm(p: dict) -> dict:
    """Holm-adjusted p-values (Aickin and Gensler, 1996), for comparison with the intervals."""
    names = sorted(p, key=p.get)
    out, run = {}, 0.0
    for i, n in enumerate(names):
        run = max(run, min(1.0, (len(names) - i) * p[n]))
        out[n] = run
    return out


def smallest_margin(
    theta, b, theta_boot, b_boot, placebo, k: int, hi: float = 10.0
) -> float | None:
    """The smallest delta at which the calibrated t rule of section 3.8 declares equivalence."""

    def inside(d):
        return (
            pv.decide_margin_t(theta, b, theta_boot, b_boot, placebo, True, d, k)
            == "inside"
        )

    if b <= 0 or not inside(hi):
        return None
    lo = 0.0
    for _ in range(60):
        mid = (lo + hi) / 2
        lo, hi = (lo, mid) if inside(mid) else (mid, hi)
    return hi


CLAIMS = {
    "RQ1": {"below": "H1: more than half of the benefit is lost when relatives are held out",
            "above": "rival: at least half of the benefit remains", "undecided": "undecided"},
    "RQ2": {"inside": "H2: the restriction changes the benefit by less than the margin",
            "below": "rival: late knowledge is worth more per term than early knowledge, by at least the margin",
            "above": "beyond the margin in the other direction (reported, not claimed)", "undecided": "cannot be decided"},
    "RQ3": {"inside": "H3: the restriction changes the benefit by less than the margin",
            "below": "rival: phenotype and interaction evidence is worth more per term than other evidence, by at least the margin",
            "above": "beyond the margin in the other direction (reported, not claimed)", "undecided": "cannot be decided"},
    "RQ4": {"above": "theta_4 > 0", "below": "theta_4 < 0", "undecided": "no detectable dependence"},
}  # fmt: skip


def claim(q: str, decision: str, in_family: bool) -> str:
    return (
        CLAIMS[q][decision]
        if in_family
        else "estimate only: the gates left it out of the family"
    )


# --- per screen ----------------------------------------------------------------------------
def bene(scr: dict, sets: pv.Sets, folds, perms) -> np.ndarray:
    return pv.benefit(
        pv.similarity(sets), scr["y"], scr["keep"], folds, perms, TOP_K, MIN_J
    )


def rq1(scr: dict, perms) -> dict:
    """Cluster-disjoint against random folds of the same sizes, 20 repeats (the folds of gate G4)."""
    s, y, keep, si = pv.similarity(scr["full"]), scr["y"], scr["keep"], scr["si"]
    cd_b, rnd_b, zeroed, alone = [], [], [], []
    for r in range(REPEATS_RQ1):
        rng = np.random.default_rng([SEED, 40 + si, 300 + r])
        cd = pv.shuffled_cluster_folds(scr["labels"], N_FOLDS, rng)
        rnd = pv.random_folds(np.bincount(cd), rng)
        b, nn = pv.benefit(s, y, keep, cd, perms, TOP_K, MIN_J), no_neighbour(s, cd)
        cd_b.append(b)
        zeroed.append(np.where(nn, 0.0, b))
        alone.append(nn)
        rnd_b.append(pv.benefit(s, y, keep, rnd, perms, TOP_K, MIN_J))
    return {"b_cd": np.mean(cd_b, axis=0), "b_rnd": np.mean(rnd_b, axis=0),
            "b_cd_zeroed": np.mean(zeroed, axis=0), "no_neighbour": np.mean(alone, axis=0)}  # fmt: skip


def random_block(scr: dict, perms) -> dict:
    """RQ2 to RQ4 under random folds, five repeats: the unrestricted graph (the margin and RQ4), the
    registered RQ2 test against its block-matched control, RQ3 against its matched removal.
    """
    si, n = scr["si"], len(scr["y"])
    sim = {k: pv.similarity(scr[k]) for k in ("full", "early", "base", "no_pheno")}
    acc: dict = {
        k: []
        for k in (
            "b_full",
            "b_early",
            "b_base",
            "c2",
            "b_no_pheno",
            "c3",
            "effect",
            "alone",
        )
    }
    for r in range(REPEATS):
        fold = equal_folds(n, np.random.default_rng([SEED, 40 + si, 400 + r]))
        for k in ("full", "early", "base", "no_pheno"):
            acc[f"b_{k}"].append(
                pv.benefit(sim[k], scr["y"], scr["keep"], fold, perms, TOP_K, MIN_J)
            )
        rng = np.random.default_rng([SEED, 40 + si, 500 + r])
        acc["c2"].append(np.mean([bene(scr, gt.rq2_control(scr, rng), fold, perms) for _ in range(N_MATCHED)], axis=0))  # fmt: skip
        rng = np.random.default_rng([SEED, 40 + si, 600 + r])
        acc["c3"].append(np.mean([bene(scr, pv.remove_matched(scr["full"], scr["no_pheno"], rng), fold, perms) for _ in range(N_MATCHED)], axis=0))  # fmt: skip
        acc["effect"].append(effect_size(scr["y"], scr["keep"], fold))
        acc["alone"].append(no_neighbour(sim["full"], fold))
    m = {k: np.mean(v, axis=0) for k, v in acc.items()}
    return {"b_full": m["b_full"], "b_early": m["b_early"], "b_base": m["b_base"], "c2": m["c2"],
            "d2": m["b_early"] - m["c2"], "U": m["b_early"] - m["b_base"], "b_no_pheno": m["b_no_pheno"],
            "c3": m["c3"], "d3": m["b_no_pheno"] - m["c3"], "effect": m["effect"],
            "no_neighbour_random": m["alone"]}  # fmt: skip


def placebo_graphs(scr: dict, kind: str, keys) -> tuple[pv.Sets, list]:
    """A placebo restriction of one screen and its controls, from blocks drawn on the union."""
    if kind == "RQ2":
        pk, ctrl = keys
        graph = gt.minus(scr["base"], pairs_of(scr["cand"], pk))
        return graph, [gt.minus(scr["base"], pairs_of(scr["cand"], ck)) for ck in ctrl]
    graph = gt.minus(scr["full"], pairs_of(scr["cand3"], keys))
    return graph, None


def placebo_contrasts(scr: dict, kind: str, keys_list) -> np.ndarray:
    """Mean contrast (scored genes) of each block placebo against its own controls, with PC5's
    settings: one fold repeat, three null draws, ten control draws."""
    si, n, out = scr["si"], len(scr["y"]), []
    for p, keys in enumerate(keys_list):
        fold = equal_folds(
            n, np.random.default_rng([SEED, 7400 + (kind == "RQ3"), si, p])
        )
        perms = gt.null_perms(
            scr["full"], PLACEBO_NULL, (SEED, 7500 + (kind == "RQ3"), si, p)
        )
        graph, controls = placebo_graphs(scr, kind, keys)
        if (
            controls is None
        ):  # RQ3: the matched removal from the terms the placebo keeps
            rng = np.random.default_rng([SEED, 7300, si, p])
            controls = [
                pv.remove_matched(scr["full"], graph, rng) for _ in range(PLACEBO_DRAWS)
            ]
        d = bene(scr, graph, fold, perms) - np.mean(
            [bene(scr, c, fold, perms) for c in controls], axis=0
        )
        out.append(float(d[scr["scored"]].mean()))
    return np.array(out)


def rq3_block_placebo_control(scr: dict, perms, keys_list) -> np.ndarray:
    """G10 failed for RQ3 in this screen: the control is the mean benefit over the placebo
    restrictions, at the contrast's own settings (section 3.7, sensitivity version made primary).
    """
    n, si, acc = len(scr["y"]), scr["si"], []
    graphs = [placebo_graphs(scr, "RQ3", keys)[0] for keys in keys_list]
    for r in range(REPEATS):
        fold = equal_folds(n, np.random.default_rng([SEED, 40 + si, 400 + r]))
        acc.append(np.mean([bene(scr, g, fold, perms) for g in graphs], axis=0))
    return np.mean(acc, axis=0)


def run_screen(scr: dict, uni: dict, status: dict, t0: float) -> dict:
    perms = gt.null_perms(scr["full"], N_NULL, (SEED, 40 + scr["si"]))
    out = rq1(scr, perms)
    print(f"{scr['name']}: RQ1 {time.time() - t0:.0f} s", flush=True)
    out |= random_block(scr, perms)
    print(f"{scr['name']}: RQ2-RQ4 {time.time() - t0:.0f} s", flush=True)
    out["placebo_RQ2"] = placebo_contrasts(scr, "RQ2", uni["rq2_keys"][scr["group"]])
    out["placebo_RQ3"] = placebo_contrasts(scr, "RQ3", uni["rq3_keys"])
    if scr["name"] in status["rq3_block_placebo_control"]:
        out["d3"] = out["b_no_pheno"] - rq3_block_placebo_control(
            scr, perms, uni["rq3_keys"]
        )
    print(f"{scr['name']}: placebos {time.time() - t0:.0f} s", flush=True)
    out["x"] = np.log2(1 + np.array([len(a) for a in scr["full"]], float))
    out["lost_RQ2"] = np.array(
        [len(a) > len(b) for a, b in zip(scr["base"], scr["early"], strict=True)]
    )
    out["lost_RQ3"] = np.array(
        [len(a) > len(b) for a, b in zip(scr["full"], scr["no_pheno"], strict=True)]
    )
    out["no_early"] = np.array([len(b) == 0 for b in scr["early"]])
    return out


# --- pooled estimates and decisions ----------------------------------------------------------
def pooled(ds, labs) -> tuple[float, np.ndarray]:
    return float(np.mean([np.mean(d) for d in ds])), pv.pooled_cluster_means(
        ds, labs, B, SEED
    )


def summary_interval(est: float, boot) -> dict:
    return {"estimate": est, "ci95": percentile(boot, 0.95), "simultaneous": percentile(boot, LEVEL),
            "p_two_sided": pv.two_sided_p(np.asarray(boot), est)}  # fmt: skip


def equivalence(q: str, names, per, scored, labs, in_family: bool) -> dict:
    """RQ2 or RQ3 pooled over `names`: calibrated by the placebos, decided by the t rule."""
    if not names:
        return {
            "screens": [],
            "in_family": False,
            "claim": "no screen passed G2 and G10: no pooled decision",
        }
    key, lost = ("d2", "lost_RQ2") if q == "RQ2" else ("d3", "lost_RQ3")
    ds = [per[n][key][scored[n]] for n in names]
    bs = [per[n]["b_full"][scored[n]] for n in names]
    lb = [labs[n] for n in names]
    theta, theta_boot = pooled(ds, lb)
    b, b_boot = pooled(bs, lb)
    plac = np.mean([per[n][f"placebo_{q}"] for n in names], axis=0)
    k = len(np.unique(np.concatenate(lb)))
    sd, cal = float(plac.std(ddof=1)), pv.calibrate(theta, plac)
    rows = {}
    for level, name in ((0.95, "ci95"), (LEVEL, "simultaneous")):
        rows[name] = list(
            pv.widened_t_interval(cal, theta_boot, sd, len(plac), k, level)
        )
        for sign, side in ((-1, "minus_margin"), (1, "plus_margin")):
            est, boot = cal + sign * DELTA * b, theta_boot + sign * DELTA * b_boot
            rows[f"{name}_{side}"] = list(
                pv.widened_t_interval(est, boot, sd, len(plac), k, level)
            )
    decision = pv.decide_margin_t(theta, b, theta_boot, b_boot, plac, True, DELTA, k)
    aff = [per[n][key][scored[n] & per[n][lost]] for n in names]
    aff_lab = [labs[n][per[n][lost][scored[n]]] for n in names]
    loss_aff, loss_boot = (
        pooled(aff, aff_lab)
        if all(len(a) for a in aff)
        else (float("nan"), np.array([np.nan]))
    )
    largest = float(
        np.mean(
            [
                np.mean(per[n]["b_full"][scored[n]] * per[n][lost][scored[n]])
                for n in names
            ]
        )
    )
    sm = smallest_margin(theta, b, theta_boot, b_boot, plac, k)
    per_screen = {}
    for n in names:
        d, p = per[n][key][scored[n]], per[n][f"placebo_{q}"]
        bt = pv.cluster_means(d, labs[n], B, SEED)
        c = pv.calibrate(float(d.mean()), p)
        per_screen[n] = {"estimate": c, "uncalibrated": float(d.mean()), "placebo_mean": float(p.mean()),
                         "placebo_sd": float(p.std(ddof=1)),
                         "ci95": list(pv.widened_t_interval(c, bt, float(p.std(ddof=1)), len(p), len(np.unique(labs[n])), 0.95)),
                         "genes_losing_a_term": int((per[n][lost] & scored[n]).sum()), "genes": int(scored[n].sum())}  # fmt: skip
    return {"screens": list(names), "in_family": in_family, "estimate": cal, "uncalibrated": theta,
            "margin": DELTA * b, "B": b, "placebo_mean": float(plac.mean()), "placebo_sd": sd, "placebos": len(plac),
            "clusters": k, **rows, "decision": decision, "claim": claim(q, decision, in_family),
            "rank_among_placebos": int((plac < theta).sum()) + 1,
            "loss_among_genes_that_lost_a_term": {"estimate": loss_aff, "ci95": percentile(loss_boot, 0.95)},
            "largest_loss_if_affected_genes_lost_all": largest,
            "smallest_margin_declaring_equivalence": sm, "smallest_margin_in_benefit": None if sm is None else sm * b,
            "tost_p": tost_t_p(cal, b, theta_boot, b_boot, sd, len(plac), k), "per_screen": per_screen}  # fmt: skip


def summarise(screens: list[dict], per: dict, status: dict) -> dict:
    names = [s["name"] for s in screens]
    scored = {s["name"]: s["scored"] for s in screens}
    labs = {s["name"]: s["labels"][s["scored"]] for s in screens}
    lab_all = [labs[n] for n in names]

    def v(n, k):
        return per[n][k][scored[n]]

    fam = status["family"]
    out: dict = {"family": fam, "gates": status, "level": LEVEL, "delta": DELTA}
    # RQ1
    d1 = [v(n, "b_cd") - 0.5 * v(n, "b_rnd") for n in names]
    est, boot = pooled(d1, lab_all)
    cd, cd_boot = pooled([v(n, "b_cd") for n in names], lab_all)
    rn, rn_boot = pooled([v(n, "b_rnd") for n in names], lab_all)
    z, z_boot = pooled(
        [v(n, "b_cd_zeroed") - 0.5 * v(n, "b_rnd") for n in names], lab_all
    )
    dec = pv.decide(boot)
    out["RQ1"] = {"in_family": fam["RQ1"], **summary_interval(est, boot), "se": float(boot.std(ddof=1)),
                  "decision": dec, "claim": claim("RQ1", dec, fam["RQ1"]),
                  "se_matches_gate_G4": None if status.get("g4_se_pooled") is None else round(float(boot.std(ddof=1)), 5) == status["g4_se_pooled"],
                  "benefit_cluster_disjoint": cd, "benefit_random": rn,
                  "retained_share": {"estimate": cd / rn, "ci95": percentile(cd_boot / rn_boot, 0.95)},
                  "without_genes_lacking_neighbours": summary_interval(z, z_boot),
                  "genes_lacking_neighbours": {n: float(v(n, "no_neighbour").sum()) for n in names},
                  "genes_lacking_neighbours_random_folds": {n: float(v(n, "no_neighbour_random").sum()) for n in names},
                  "genes_without_annotation": {s["name"]: int(sum(len(a) == 0 for a, m in zip(s["full"], s["scored"], strict=True) if m)) for s in screens},
                  "r0": status.get("r0", {}),
                  "per_screen": {n: summary_interval(float(d.mean()), pv.cluster_means(d, labs[n], B, SEED)) | {"genes": int(len(d))}
                                 for n, d in zip(names, d1, strict=True)}}  # fmt: skip
    # the margin's benefit, all screens
    b, b_boot = pooled([v(n, "b_full") for n in names], lab_all)
    out["B"] = summary_interval(b, b_boot) | {"margin": DELTA * b}
    # RQ2 over the screens that G2 and G10 keep; RQ3 over all
    out["RQ2"] = equivalence(
        "RQ2", status["rq2_screens"], per, scored, labs, fam["RQ2"]
    )
    out["RQ3"] = equivalence("RQ3", names, per, scored, labs, fam["RQ3"])
    keep = list(status["rq2_screens"])
    if keep:
        u, u_boot = pooled([v(n, "U") for n in keep], [labs[n] for n in keep])
        out["RQ2"]["U_secondary"] = summary_interval(u, u_boot)
        ne = [~per[n]["no_early"][scored[n]] for n in keep]
        t, t_boot = pooled([v(n, "d2")[m] for n, m in zip(keep, ne, strict=True)], [labs[n][m] for n, m in zip(keep, ne, strict=True)])  # fmt: skip
        out["RQ2"]["without_genes_lacking_early_pairs_secondary"] = summary_interval(t, t_boot) | {
            "genes_lacking_early_pairs": {n: int((~m).sum()) for n, m in zip(keep, ne, strict=True)}}  # fmt: skip
    # RQ4
    xs, ys, spreads, est4 = [], [], [], []
    for n, s in zip(names, screens, strict=True):
        m = scored[n]
        x = np.column_stack([np.ones(m.sum()), per[n]["x"][m], np.log(per[n]["effect"][m]),
                             np.log(s["cells"][m]), np.log1p(s["control_expr"][m])])  # fmt: skip
        xs.append(x)
        ys.append(per[n]["b_full"][m])
        spreads.append(spread(per[n]["x"][m]))
        est4.append(float(ols(x, ys[-1])[1] * spreads[-1]))
    boot4 = pooled_slopes(xs, ys, lab_all, spreads, B, SEED)
    est = float(np.mean(est4))
    dec = pv.decide(boot4)
    out["RQ4"] = {"in_family": fam["RQ4"], **summary_interval(est, boot4), "decision": dec, "claim": claim("RQ4", dec, True),
                  "per_screen": {n: {"estimate": e, "spread_p10_p90": sp} for n, e, sp in zip(names, est4, spreads, strict=True)}}  # fmt: skip
    # Holm for comparison: RQ1 and RQ4 two-sided, RQ2 and RQ3 equivalence (t form)
    ps = {"RQ1": out["RQ1"]["p_two_sided"], "RQ2": out["RQ2"]["tost_p"], "RQ3": out["RQ3"]["tost_p"], "RQ4": out["RQ4"]["p_two_sided"]}  # fmt: skip
    out["holm_for_comparison"] = holm({q: p for q, p in ps.items() if fam[q]})
    return out


def gate_status(path: Path = gt.OUT) -> dict:
    """What the gates decided (section 3.11): screens of the pooled RQ2 decision (G2 coverage, G10),
    screens whose RQ3 control becomes the block-placebo version (G10), and the family (G3, G4).
    """

    def g(n):
        return json.loads((path / f"{n}.json").read_text())

    g2 = {s: g(f"G2_{s}") for s in SCREENS}
    g10 = {s: g(f"G10_{s}")["per_restriction"] for s in SCREENS}
    assert all(
        x["dates"]["matches"] for x in g2.values()
    ), "a pre-screen release does not match its date"
    rq2 = [s for s in SCREENS if g2[s]["coverage_passes"] and g10[s]["RQ2"]["within"]]
    g3, g4 = g("G3"), g("G4")
    return {"rq2_screens": rq2, "rq3_block_placebo_control": [s for s in SCREENS if not g10[s]["RQ3"]["within"]],
            "family": {"RQ1": bool(g4["passes"]), "RQ2": bool(g3["RQ2"]["in_family"]) and bool(rq2),
                       "RQ3": bool(g3["RQ3"]["in_family"]), "RQ4": True},
            "r0": {s: g(f"r0_{s}")["r0"] for s in SCREENS},
        "g4_se_pooled": g4.get("se_pooled")}  # fmt: skip


# --- inputs ------------------------------------------------------------------------------------
def derive(
    name: str,
    si: int,
    nodes: list[str],
    grp: dict,
    ann_u: list[dict],
    index_u: dict,
    aspect: dict,
) -> dict:
    """A screen's graphs, subset from the union of its date group (RQ2) and of all screens (RQ1, RQ3,
    RQ4); every quantity is per gene, so subsetting equals computing on the screen."""
    j = [grp["index"][n] for n in nodes]
    base, early, flagged = (
        [grp[k][i] for i in j] for k in ("base", "early", "flagged")
    )
    real, cand = pv.blocks_by_reference(flagged, lambda r: r[2])
    ann = [ann_u[index_u[n]] for n in nodes]
    return {"name": name, "si": si, "group": GROUP.get(name, grp.get("group")), "nodes": nodes,
            "base": base, "early": early, "real": real, "cand": cand, "ann": ann,
            "full": pv.sets_where(ann, lambda r: True), "no_pheno": pv.sets_where(ann, lambda r: r[0] not in PHENOTYPE),
            "cand3": aspect_blocks(ann, lambda r: r[0] in PHENOTYPE, aspect)[1]}  # fmt: skip


def placebo_keys(grps: dict, ann_u: list[dict], aspect: dict) -> dict:
    """Placebo blocks drawn once on the unions, so that every screen that shares a restriction has the
    same papers flagged (section 3.8)."""
    rq2 = {g: [rq2_placebo_keys(grps[g], np.random.default_rng([SEED, 7000, gi, p])) for p in range(N_PLACEBOS)]
           for gi, g in enumerate(GROUPS) if g in grps}  # fmt: skip
    full_u = pv.sets_where(ann_u, lambda r: True)
    real3, cand3 = aspect_blocks(ann_u, lambda r: r[0] in PHENOTYPE, aspect)
    rq3, other = [], 0
    for p in range(N_PLACEBOS):
        keys, o = aspect_placebo_keys(
            real3, cand3, full_u, np.random.default_rng([SEED, 7200, p])
        )
        rq3.append(keys)
        other += o
    return {"rq2_keys": rq2, "rq3_keys": rq3, "rq3_blocks_without_same_aspect": other}


def load_real(responses=None) -> tuple[list[dict], dict]:
    """The four confirmatory screens. `responses(screen, list)` defaults to gates.responses (the
    outcomes); the smoke run passes synthetic responses of the real shape."""
    responses = responses or gt.responses
    labels = gt.union_clusters()
    lists = {s: gt.load_list(s) for s in SCREENS}
    nodes = {s: lists[s]["gene"].tolist() for s in SCREENS}
    union = sorted(set().union(*nodes.values()))
    rows, syn = gt._registered()
    ann_u, aspect = pv.by_node(union, rows, syn), term_aspects(GAF)
    index_u = {n: i for i, n in enumerate(union)}
    grps = {}
    for g in GROUPS:
        gn = sorted(set().union(*(nodes[s] for s in SCREENS if GROUP[s] == g)))
        gr = gt.graphs(gn, g)
        grps[g] = {"group": g, "index": {n: i for i, n in enumerate(gn)}, "base": gr["base"], "early": gr["early"],
                   "flagged": gr["flagged"], "real": gr["real"], "cand": gr["cand"]}  # fmt: skip
    screens = []
    for si, s in enumerate(SCREENS):
        lst = lists[s]
        y, keep, dropped = responses(s, lst)
        scr = derive(s, si, nodes[s], grps[GROUP[s]], ann_u, index_u, aspect)
        table = (
            gt.obs_table(gt.BULK[s])
            if s in gt.BULK
            else pd.read_csv(gt.OUT / f"nadig_{s}_table.csv")
        )
        ctrl = table.set_index(table["label"].astype(str))["control_expr"].astype(float)
        scr |= {"y": y, "keep": keep, "measured_genes_dropped": dropped, "labels": labels[s],
                "scored": lst["scored"].to_numpy(bool), "cells": lst["cells"].to_numpy(float),
                "control_expr": ctrl.loc[lst["label"].astype(str)].to_numpy(float)}  # fmt: skip
        screens.append(scr)
    return screens, placebo_keys(grps, ann_u, aspect)


def synthetic_world(n_union: int = 300, n_screen: int = 200, p: int = 40, n_terms: int = 240,
                    n_papers: int = 300, seed: int = SEED) -> tuple[list[dict], dict, dict]:  # fmt: skip
    """Four synthetic screens with the structure of the real ones: shared genes, GO-like terms with
    papers, evidence codes, early and late pairs, responses that follow the terms, union clusters.
    """
    from deltaaudit.eval.stats import go_clusters

    rng = np.random.default_rng([seed, 999])
    union = [f"G{i:04d}" for i in range(n_union)]
    terms = [f"GO:{j:07d}" for j in range(n_terms)]
    aspect = {t: "PFC"[j % 3] for j, t in enumerate(terms)}
    pop = 1.0 / np.arange(1, n_terms + 1) ** 0.9
    pop /= pop.sum()
    late_paper = rng.random(n_papers) < 0.25
    codes = np.array(["IDA", "IPI", "IEA", "IMP", "IGI", "ISS", "IBA", "HMP"])
    ann_u, flagged = [], []
    for _ in union:
        d, f = {}, {}
        for t in rng.choice(terms, size=int(rng.integers(3, 20)), replace=False, p=pop):
            rows = []
            for _ in range(int(rng.integers(1, 3))):
                paper = int(rng.integers(0, n_papers)) if rng.random() > 0.2 else None
                rows.append(
                    (str(rng.choice(codes)), None if paper is None else 10_000 + paper)
                )
            d[t] = rows
            f[t] = [(c, f"PMID:{pm}" if pm is not None else f"GO_REF:{int(rng.integers(0, 5)):07d}",
                     pm is not None and bool(late_paper[pm - 10_000])) for c, pm in rows]  # fmt: skip
        ann_u.append(d)
        flagged.append(f)
    base = [set(f) for f in flagged]
    early = [{t for t, rs in f.items() if not all(r[2] for r in rs)} for f in flagged]
    vec = {t: rng.normal(0, 1, p) for t in terms}
    signal = np.array(
        [np.sum([vec[t] for t in d], axis=0) / math.sqrt(len(d)) for d in ann_u]
    )
    full_u = pv.sets_where(ann_u, lambda r: True)
    labels_u = np.asarray(go_clusters(full_u, CUT))
    index_u = {n: i for i, n in enumerate(union)}
    members = [
        sorted(rng.choice(n_union, size=n_screen, replace=False)) for _ in SCREENS
    ]
    grps = {}
    for g in GROUPS:
        gi = sorted(
            set().union(
                *(set(members[i]) for i, s in enumerate(SCREENS) if GROUP[s] == g)
            )
        )
        gn = [union[i] for i in gi]
        sub_f = [flagged[i] for i in gi]
        real, cand = pv.blocks_by_reference(sub_f, lambda r: r[2])
        grps[g] = {"group": g, "index": {n: i for i, n in enumerate(gn)}, "base": [base[i] for i in gi],
                   "early": [early[i] for i in gi], "flagged": sub_f, "real": real, "cand": cand}  # fmt: skip
    screens = []
    for si, s in enumerate(SCREENS):
        idx = members[si]
        nodes = [union[i] for i in idx]
        scr = derive(s, si, nodes, grps[GROUP[s]], ann_u, index_u, aspect)
        y = signal[idx] + rng.normal(0, 1.5, (len(idx), p))
        keep = np.ones((len(idx), p), bool)
        keep[np.arange(len(idx)), rng.integers(0, p, len(idx))] = False
        scored = (
            np.ones(len(idx), bool) if s != "k562_gw" else rng.random(len(idx)) < 0.6
        )
        scr |= {"y": y, "keep": keep, "measured_genes_dropped": 0, "labels": labels_u[idx], "scored": scored,
                "cells": rng.integers(30, 300, len(idx)).astype(float), "control_expr": rng.gamma(2.0, 2.0, len(idx))}  # fmt: skip
        screens.append(scr)
    status = {"rq2_screens": list(SCREENS), "rq3_block_placebo_control": [],
              "family": {"RQ1": True, "RQ2": True, "RQ3": True, "RQ4": True}, "r0": {}}  # fmt: skip
    return screens, placebo_keys(grps, ann_u, aspect), status


# --- runs -----------------------------------------------------------------------------------------
def jsonable(x):
    if isinstance(x, dict):
        return {str(k): jsonable(v) for k, v in x.items()}
    if isinstance(x, (list, tuple)):
        return [jsonable(v) for v in x]
    if isinstance(x, (np.floating, float)):
        return None if not math.isfinite(float(x)) else round(float(x), 6)
    if isinstance(x, (np.integer, np.bool_)):
        return x.item()
    return x


def analyse(screens: list[dict], uni: dict, status: dict, mode: str) -> dict:
    t0, per = time.time(), {}
    for scr in screens:
        per[scr["name"]] = run_screen(scr, uni, status, t0)
    out = summarise(screens, per, status)
    out |= {"mode": mode, "settings": {"folds": N_FOLDS, "repeats_rq1": REPEATS_RQ1, "repeats": REPEATS,
            "null_draws": N_NULL, "matched_draws": N_MATCHED, "placebos": N_PLACEBOS, "placebo_draws": PLACEBO_DRAWS,
            "placebo_null_draws": PLACEBO_NULL, "bootstrap": B, "seed": SEED, "k": TOP_K, "min_jaccard": MIN_J},
            "genes": {s["name"]: int(len(s["y"])) for s in screens}, "scored": {s["name"]: int(s["scored"].sum()) for s in screens},
            "rq3_blocks_without_same_aspect": uni["rq3_blocks_without_same_aspect"]}  # fmt: skip
    OUT.mkdir(parents=True, exist_ok=True)
    text = json.dumps(jsonable(out), indent=1, sort_keys=True) + "\n"
    (OUT / f"{mode}.json").write_text(text)
    for s in screens:
        np.savez_compressed(OUT / f"{mode}_{s['name']}.npz", genes=np.array(s["nodes"]),
                            **{k: v for k, v in per[s["name"]].items() if isinstance(v, np.ndarray)})  # fmt: skip
    print(json.dumps({"mode": mode, "sha256": hashlib.sha256(text.encode()).hexdigest(), "seconds": round(time.time() - t0)}))  # fmt: skip
    return out


def require_step2() -> None:
    """The primary run reads the outcomes: only after the addendum is released (its git tag exists)
    and only with the code that the addendum hashed (G11)."""
    import subprocess

    tag = subprocess.run(["git", "tag", "--list", STEP2_TAG], capture_output=True, text=True).stdout.strip()  # fmt: skip
    if tag != STEP2_TAG or not STEP2_HASHES.exists():
        sys.exit(
            f"the addendum ({STEP2_TAG}) is not released: no confirmatory outcome is opened"
        )
    for line in STEP2_HASHES.read_text().splitlines():
        digest, path = line.split(maxsplit=1)
        if hashlib.sha256(Path(path).read_bytes()).hexdigest() != digest:
            sys.exit(f"{path} differs from the addendum's hash: stopped")


def smoke() -> None:
    """Times the parts of one screen's primary analysis at the real sizes, on synthetic responses of
    the real shape (no outcome is read), and projects the whole primary analysis (section 3.17).
    """
    import anndata as ad

    from deltaaudit.eval.metrics import target_mask

    def shape_only(screen, lst):
        if screen in gt.BULK:
            genes = (
                ad.read_h5ad(gt.BULK[screen], backed="r")
                .var["gene_name"]
                .astype(str)
                .to_numpy()
            )
        else:
            genes = np.load(Path("data/processed") / f"nadig_{screen}" / "pseudobulk.npz", allow_pickle=True)["genes"].astype(str)  # fmt: skip
        rng = np.random.default_rng([SEED, 8000, len(lst)])
        return (
            rng.normal(size=(len(lst), len(genes))),
            ~target_mask([[n] for n in lst["gene"]], genes),
            0,
        )

    screens, uni = load_real(shape_only)
    out = {}
    for scr in screens:
        n, t = len(scr["y"]), {}
        perms = gt.null_perms(scr["full"], N_NULL, (SEED, 1))
        perms3 = perms[:PLACEBO_NULL]
        fold = equal_folds(n, np.random.default_rng([SEED, 2]))
        rng = np.random.default_rng([SEED, 3])
        c = time.time()
        s = pv.similarity(scr["full"])
        t["similarity"] = time.time() - c
        c = time.time()
        pv.benefit(s, scr["y"], scr["keep"], fold, perms, TOP_K, MIN_J)
        t["benefit_10"] = time.time() - c
        c = time.time()
        pv.benefit(s, scr["y"], scr["keep"], fold, perms3, TOP_K, MIN_J)
        t["benefit_3"] = time.time() - c
        c = time.time()
        gt.rq2_control(scr, rng)
        t["rq2_control"] = time.time() - c
        c = time.time()
        pv.remove_matched(scr["full"], scr["no_pheno"], rng)
        t["matched"] = time.time() - c
        c = time.time()
        no_neighbour(s, fold)
        t["no_neighbour"] = time.time() - c
        b10, b3 = t["similarity"] + t["benefit_10"], t["similarity"] + t["benefit_3"]
        hours = {}
        for p in (20, 50):
            sec = (2 * REPEATS_RQ1 * t["benefit_10"] + REPEATS_RQ1 * t["no_neighbour"] + 5 * t["similarity"]
                   + REPEATS * (4 * t["benefit_10"] + N_MATCHED * (t["rq2_control"] + b10)
                                + N_MATCHED * (t["matched"] + b10))
                   + 2 * p * (1 + PLACEBO_DRAWS) * b3 + p * PLACEBO_DRAWS * t["matched"])  # fmt: skip
            hours[p] = sec / 3600
        out[scr["name"]] = {"genes": n, "measured": int(scr["y"].shape[1]), "seconds": {k: round(v, 3) for k, v in t.items()},
                            "projected_hours": {p: round(h, 2) for p, h in hours.items()}}  # fmt: skip
        print(scr["name"], out[scr["name"]], flush=True)
    out["total_projected_hours"] = {
        p: round(sum(out[s]["projected_hours"][p] for s in SCREENS), 2)
        for p in (20, 50)
    }
    OUT.mkdir(parents=True, exist_ok=True)
    (OUT / "smoke.json").write_text(json.dumps(jsonable(out), indent=1) + "\n")
    print(json.dumps(jsonable(out["total_projected_hours"])))


if __name__ == "__main__":
    mode = sys.argv[1]
    if mode == "synthetic":
        analyse(*synthetic_world(), mode="synthetic")
    elif mode == "smoke":
        smoke()
    elif mode == "primary":
        require_step2()
        screens, uni = load_real()
        analyse(screens, uni, gate_status(), mode="primary")
    else:
        sys.exit(f"unknown mode {mode}")
