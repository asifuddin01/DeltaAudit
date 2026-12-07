"""Building blocks of the provenance study (paper/03_methodology.md).

Annotation sets, restrictions and their matched controls, folds, the neighbour average, skill,
benefit and inference. Pure functions, no file output. Tests: tests/test_provenance.py.
"""

import csv
import functools
import gzip
import math
from collections import Counter
from pathlib import Path

import numpy as np
from scipy import sparse
from scipy.stats import beta, norm
from scipy.stats import t as student_t

from deltaaudit.data.go_graph import (
    ASPECT,
    EVIDENCE,
    GO_ID,
    QUALIFIER,
    SYMBOL,
    jaccard_matrix,
    read_gaf,
)
from deltaaudit.eval.metrics import pearson_or_zero

Sets = list[set[str]]
Rows = list[tuple[str, str, str, int | None]]  # symbol, term, evidence, first PubMed id
TOL = 1e-8  # a prediction whose spread is below this is constant and scores 0
FAMILY_LEVEL = 1 - 0.05 / 4  # four questions share 5% (section 3.8)


# --- annotation -------------------------------------------------------------------------
def read_rows(path: Path, aspects: list[str]) -> tuple[Rows, dict[str, str]]:
    """Every non-NOT annotation row, and the unambiguous synonyms of the same file."""
    rows: Rows = []
    with gzip.open(path, "rt", newline="") as f:
        for r in csv.reader(f, delimiter="\t", quoting=csv.QUOTE_NONE):
            if not r or r[0].startswith("!") or "NOT" in r[QUALIFIER].split("|"):
                continue
            if r[ASPECT] not in aspects:
                continue
            ids = [int(x[5:]) for x in r[5].split("|") if x[:5] == "PMID:" and x[5:].isdigit()]  # fmt: skip
            rows.append((r[SYMBOL], r[GO_ID], r[EVIDENCE], min(ids) if ids else None))
    return rows, read_gaf(path, aspects, [])[1]


def by_node(nodes: list[str], rows: Rows, synonyms: dict[str, str]) -> list[dict]:
    """Per node: term -> [(evidence, first PubMed id), ...]. Old gene names go by synonym."""
    table: dict[str, dict] = {}
    for symbol, term, code, pmid in rows:
        table.setdefault(symbol, {}).setdefault(term, []).append((code, pmid))
    return [
        table[n] if n in table else table.get(synonyms.get(n, ""), {}) for n in nodes
    ]


def sets_where(ann: list[dict], keep) -> Sets:
    """Terms with at least one supporting row that `keep` accepts. A row is (code, pmid)."""
    return [{t for t, rs in d.items() if any(keep(r) for r in rs)} for d in ann]


def remove_random(sets: Sets, n_lost, rng, eligible: Sets | None = None) -> Sets:
    """Per gene, remove n_lost terms drawn at random from `eligible` (default: all of them)."""
    out = []
    for i, s in enumerate(sets):
        pool = sorted(s if eligible is None else s & eligible[i])
        gone = rng.permutation(len(pool))[: int(n_lost[i])]
        out.append(s - {pool[j] for j in gone})
    return out


def remove_other(
    sets: Sets, kept: Sets, n_lost, rng, eligible: Sets | None = None
) -> Sets:
    """Matched control: per gene, remove n_lost random terms that the restriction keeps (and that are
    in `eligible`), all of them if there are fewer. The restricted terms stay (pilot_amendment_3.md).
    """
    if eligible is not None:
        kept = [k & e for k, e in zip(kept, eligible, strict=True)]
    return remove_random(sets, n_lost, rng, kept)


def remove_matched(full: Sets, kept: Sets, rng, eligible: Sets | None = None) -> Sets:
    """Matched control (pilot_amendment_4.md): per gene, every removed term is replaced by the removal of
    the *other* term (kept, and in `eligible`) that is closest in frequency, with one random order of ties
    for all genes of a draw. Where other terms run out, restricted terms go at random, so that every gene
    keeps as many terms as under the restriction.
    """
    freq = Counter(t for s in full for t in s)
    order = dict(zip(sorted(freq), rng.random(len(freq)), strict=True))
    out = []
    for i, (s, k) in enumerate(zip(full, kept, strict=True)):
        pool = sorted(k if eligible is None else k & eligible[i])
        gone: set[str] = set()
        for t in sorted(s - k, key=order.__getitem__)[: len(pool)]:
            c = min(pool, key=lambda c: (abs(math.log(freq[c] / freq[t])), order[c]))
            pool.remove(c)
            gone.add(c)
        left = sorted(s - gone - k)
        extra = len(s) - len(gone) - len(k)
        out.append(s - gone - {left[j] for j in rng.permutation(len(left))[:extra]})
    return out


def pair_reference(keys) -> str:
    """A pair's reference: the smallest PubMed id among its rows' keys, else the smallest key."""
    pm = [int(k[5:]) for k in keys if k[:5] == "PMID:"]
    return f"PMID:{min(pm)}" if pm else min(keys)


def blocks_by_reference(ann: list[dict], flag) -> tuple[dict, dict]:
    """Pairs (gene, term) by reference (Amendment 10). Rows are (code, reference key, ...). Real:
    pairs all of whose rows `flag` accepts, by the pair's reference. Candidates: pairs with no flagged
    row and a single reference, by that reference."""
    real: dict = {}
    cand: dict = {}
    for i, d in enumerate(ann):
        for t, rs in d.items():
            flags, keys = [flag(r) for r in rs], {r[1] for r in rs}
            if all(flags):
                real.setdefault(pair_reference(keys), []).append((i, t))
            elif not any(flags) and len(keys) == 1:
                cand.setdefault(next(iter(keys)), []).append((i, t))
    return real, cand


def block_matched(real: dict, cand: dict, full: Sets, rng, nearest: int = 10, keys_out: list | None = None) -> set:  # fmt: skip
    """Block-matched removal (Amendment 10): for each real block, in a random order, unused candidate
    blocks are added until its number of pairs is reached, each time one drawn among the `nearest`
    closest in shape (log of the pairs still needed; the real block's mean log annotation frequency),
    never one with more pairs than are still needed. Returns the candidate pairs chosen, and appends
    the chosen candidates' keys to `keys_out` if one is given."""
    freq = Counter(t for s in full for t in s)

    def mean_log(pairs):
        return float(np.mean([math.log(max(freq[t], 1)) for _, t in pairs]))

    keys = sorted(cand)
    size = np.array([len(cand[k]) for k in keys], dtype=int)
    table = np.array(
        [[math.log(len(cand[k])), mean_log(cand[k])] for k in keys]
    ).reshape(-1, 2)
    used, chosen = np.zeros(len(keys), bool), set()
    blocks = [real[k] for k in sorted(real)]
    for j in rng.permutation(len(blocks)):
        need, target = len(set(blocks[j])), mean_log(blocks[j])
        while need > 0 and len(keys):
            dist = np.abs(table[:, 0] - math.log(need)) + np.abs(table[:, 1] - target)
            dist[used | (size > need)] = np.inf
            fits = int(np.isfinite(dist).sum())
            if fits == 0:
                break
            pick = int(
                rng.choice(np.argsort(dist, kind="stable")[: min(nearest, fits)])
            )
            used[pick] = True
            if keys_out is not None:
                keys_out.append(keys[pick])
            new = set(cand[keys[pick]]) - chosen
            chosen |= new
            need -= len(new)
    return chosen


def thin(sets: Sets, n, rng) -> Sets:
    """At most n[i] randomly chosen terms of each gene."""
    return remove_random(
        sets, [max(len(s) - k, 0) for s, k in zip(sets, n, strict=True)], rng
    )


def similarity(sets: Sets) -> np.ndarray:
    s = jaccard_matrix(sets)
    np.fill_diagonal(s, 0.0)
    return s


# --- folds and null priors --------------------------------------------------------------
def cluster_folds(labels: np.ndarray, n_folds: int, rng) -> np.ndarray:
    """Whole clusters, largest first (ties in random order), into the smallest fold."""
    _, inv, size = np.unique(labels, return_inverse=True, return_counts=True)
    order = np.lexsort((rng.random(len(size)), -size))
    load, fold = np.zeros(n_folds), np.empty(len(size), dtype=int)
    for c in order:
        fold[c] = int(load.argmin())
        load[fold[c]] += size[c]
    return fold[inv]


def shuffled_cluster_folds(labels: np.ndarray, n_folds: int, rng) -> np.ndarray:
    """Whole clusters in random order, each into the currently smallest fold (the confirmatory analysis,
    section 3.7): unlike cluster_folds, which places the largest first, the large clusters share folds
    differently from one repeat to the next. Fold sizes differ by at most the largest cluster.
    """
    _, inv, size = np.unique(labels, return_inverse=True, return_counts=True)
    load, fold = np.zeros(n_folds), np.empty(len(size), dtype=int)
    for c in rng.permutation(len(size)):
        fold[c] = int(load.argmin())
        load[fold[c]] += size[c]
    return fold[inv]


def random_folds(sizes, rng) -> np.ndarray:
    return rng.permutation(np.repeat(np.arange(len(sizes)), sizes))


def permute_within(strata: np.ndarray, rng) -> np.ndarray:
    """A permutation of the genes that moves each one only within its stratum."""
    perm = np.arange(len(strata))
    for s in np.unique(strata):
        idx = np.flatnonzero(strata == s)
        perm[idx] = rng.permutation(idx)
    return perm


# --- predictor, skill, benefit ----------------------------------------------------------
@functools.lru_cache(maxsize=1)
def _tie_breaker(shape: tuple[int, int]) -> np.ndarray:
    tie = np.random.default_rng(0).random(shape) * 1e-9
    # cached: the same array serves every call of this shape
    tie.flags.writeable = False
    return tie


def _top_k(s, test, train, k: int, tau: float, tie):
    """Similarities, indices (into train) and weights of each test gene's k most similar training genes."""
    sub = s[np.ix_(test, train)]
    rank = sub + (_tie_breaker(sub.shape) if tie is None else tie[np.ix_(test, train)])
    k = min(k, sub.shape[1])
    top = np.argpartition(-rank, k - 1, axis=1)[:, :k]
    vals = sub[np.arange(len(test))[:, None], top]
    return top, np.where(vals >= tau, vals, 0.0)


def neighbour_average(s, y, test, train, k: int, tau: float, tie=None) -> np.ndarray:
    """Similarity-weighted mean response of the k most similar training genes (s >= tau);
    the training mean where there is none. The weights form a sparse matrix with at most k entries per
    row, so the cost grows with k instead of the number of training genes (section 3.15); it gives the
    predictions of neighbour_average_dense up to rounding."""
    top, w = _top_k(s, test, train, k, tau, tie)
    total = w.sum(axis=1)
    y_train = y[train]
    pred = np.tile(y_train.mean(axis=0), (len(test), 1)).astype(np.float64)
    has = total > 0
    if has.any():
        rows, kk = int(has.sum()), top.shape[1]
        weights = sparse.csr_matrix(
            (w[has].ravel(), top[has].ravel(), np.arange(0, rows * kk + 1, kk)),
            shape=(rows, len(train)),
        )
        pred[has] = (weights @ y_train) / total[has, None]
    return pred


def neighbour_average_dense(s, y, test, train, k: int, tau: float, tie=None):
    """The dense version used by the pilot and the controls, kept to check the sparse one."""
    sub = s[np.ix_(test, train)]
    rank = sub + (_tie_breaker(sub.shape) if tie is None else tie[np.ix_(test, train)])
    k = min(k, sub.shape[1])
    top = np.argpartition(-rank, k - 1, axis=1)[:, :k]
    w = np.zeros_like(sub)
    r = np.arange(len(test))[:, None]
    w[r, top] = np.where(sub[r, top] >= tau, sub[r, top], 0.0)
    total = w.sum(axis=1)
    pred = np.tile(y[train].mean(axis=0), (len(test), 1)).astype(np.float64)
    has = total > 0
    pred[has] = (w[has] @ y[train]) / total[has, None]
    return pred


def skill(s, y, keep, folds, k: int, tau: float, dense: bool = False) -> np.ndarray:
    """pspec_r of every gene when its fold is held out (0 for a constant prediction)."""
    out, tie = np.empty(len(y)), _tie_breaker(s.shape)
    predict = neighbour_average_dense if dense else neighbour_average
    for f in np.unique(folds):
        test, train = np.flatnonzero(folds == f), np.flatnonzero(folds != f)
        mu = y[train].mean(axis=0)
        pred = predict(s, y, test, train, k, tau, tie)
        out[test] = pearson_or_zero(pred - mu, y[test] - mu, keep[test], TOL)[0]
    return out


def benefit(s, y, keep, folds, perms, k: int, tau: float) -> np.ndarray:
    """Skill with the prior minus mean skill with the relabelled prior."""
    null = [skill(s[np.ix_(p, p)], y, keep, folds, k, tau) for p in perms]
    return skill(s, y, keep, folds, k, tau) - np.mean(null, axis=0)


# --- inference --------------------------------------------------------------------------
def _resample(labels: np.ndarray, n_boot: int, seed: int) -> tuple[np.ndarray, ...]:
    _, inv = np.unique(labels, return_inverse=True)
    n = inv.max() + 1
    return inv, np.random.default_rng(seed).integers(0, n, size=(n_boot, n))


def cluster_means(d: np.ndarray, labels: np.ndarray, n_boot: int, seed: int):
    """Bootstrap means when whole clusters are resampled."""
    inv, idx = _resample(labels, n_boot, seed)
    s, c = np.bincount(inv, weights=d), np.bincount(inv)
    return s[idx].sum(axis=1) / c[idx].sum(axis=1)


def pooled_from_draws(ds, labels, draws: np.ndarray, n_clusters: int) -> np.ndarray:
    """Equal-weight mean over screens of each screen's mean over the genes of the drawn clusters.
    labels: per screen, the union cluster index (0 .. n_clusters - 1) of each gene; draws: n_boot x
    n_clusters cluster indices drawn with replacement, the same for every screen (section 3.8).
    """
    nb = len(draws)
    mult = np.zeros((nb, n_clusters))
    np.add.at(mult, (np.repeat(np.arange(nb), draws.shape[1]), draws.ravel()), 1)
    means = []
    for d, lab in zip(ds, labels, strict=True):
        s = np.bincount(lab, weights=d, minlength=n_clusters)
        c = np.bincount(lab, minlength=n_clusters).astype(float)
        num, den = mult @ s, mult @ c
        means.append(np.divide(num, den, out=np.full(nb, np.nan), where=den > 0))
    return np.nanmean(np.vstack(means), axis=0)


def pooled_cluster_means(ds, labels, n_boot: int, seed: int) -> np.ndarray:
    """Cluster bootstrap of the equal-weight mean over screens: the clusters of the union of the screens'
    genes are drawn once per replicate and the same draw is applied in every screen, so that a gene
    measured in several screens moves together in all of them (section 3.8). With one screen it is
    cluster_means."""
    _, inv = np.unique(
        np.concatenate([np.asarray(x) for x in labels]), return_inverse=True
    )
    cuts = np.cumsum([len(x) for x in labels])[:-1]
    k = int(inv.max()) + 1
    draws = np.random.default_rng(seed).integers(0, k, size=(n_boot, k))
    return pooled_from_draws(ds, np.split(inv, cuts), draws, k)


def t_quantile(df: float, level: float = FAMILY_LEVEL) -> float:
    return float(student_t.ppf(1 - (1 - level) / 2, df))


def equivalence_power(
    se_boot: float, sd_placebo: float, n_placebo: int, n_clusters: int, margin: float,
    level: float = FAMILY_LEVEL,
) -> float:  # fmt: skip
    """Power at zero difference to conclude equivalence with the t interval of section 3.8: s^2 the
    bootstrap variance plus sd_placebo^2 (1 + 1/P), Satterthwaite's degrees of freedom (gate G3).
    """
    v_boot, v_plac = se_boot**2, sd_placebo**2 * (1 + 1 / n_placebo)
    df = (v_boot + v_plac) ** 2 / (
        v_plac**2 / (n_placebo - 1) + v_boot**2 / (n_clusters - 1)
    )
    s = math.sqrt(v_boot + v_plac)
    return max(2 * float(norm.cdf(margin / s - t_quantile(df, level))) - 1, 0.0)


def cluster_slopes(x: np.ndarray, y: np.ndarray, labels, n_boot: int, seed: int):
    """Bootstrap least-squares coefficients (n_boot x columns of x), clusters resampled."""
    inv, idx = _resample(labels, n_boot, seed)
    n, p = inv.max() + 1, x.shape[1]
    xx, xy = np.zeros((n, p, p)), np.zeros((n, p))
    np.add.at(xx, inv, x[:, :, None] * x[:, None, :])
    np.add.at(xy, inv, x * y[:, None])
    # ponytail: idx is n_boot x clusters; loop in chunks if memory ever bites
    return np.linalg.solve(xx[idx].sum(axis=1), xy[idx].sum(axis=1)[..., None])[..., 0]


def widen(boot: np.ndarray, sd_draws: float, n_draws: int, seed: int) -> np.ndarray:
    """A restricted-minus-control bootstrap distribution with the variance of the random removal added:
    one removal against the mean of n_draws (RQ2 and RQ3, pilot_amendment_2.md). Used by the placebo
    runs of PC3; the analysis uses decide_margin_t (pilot_amendment_8.md)."""
    noise = np.random.default_rng(seed).normal(0.0, 1.0, len(boot))
    return boot + noise * sd_draws * np.sqrt(1 + 1 / n_draws)


def needs_calibration(placebo_mean: float, margin: float, share: float = 0.1) -> bool:
    """Criterion (a) of the block placebo (pilot_amendment_4.md): a mean placebo contrast beyond 10% of
    the margin, in either direction, means that the contrast is calibrated (pilot_amendment_6.md).
    """
    return abs(placebo_mean) > share * margin


def placebo_adjust(
    boot: np.ndarray, placebo: np.ndarray, calibrate: bool, seed: int
) -> np.ndarray:
    """Bootstrap draws of a restricted-minus-control contrast, widened by the spread between block
    placebos: a normal variable of variance sigma^2, the variance of the placebo contrasts
    (pilot_amendment_4.md). Calibrated (pilot_amendment_6.md): the placebo mean is subtracted and its
    uncertainty added, so the variance added is sigma^2 (1 + 1/P) for P placebos. The decision of the
    analysis no longer uses it: decide_margin_t replaced it (pilot_amendment_8.md)."""
    placebo = np.asarray(placebo, dtype=float)
    sd = float(placebo.std(ddof=1))
    scale = sd * np.sqrt(1 + 1 / len(placebo)) if calibrate else sd
    shift = float(placebo.mean()) if calibrate else 0.0
    noise = np.random.default_rng(seed).normal(0.0, 1.0, len(boot))
    return boot - shift + noise * scale


def two_sided_p(boot: np.ndarray, obs: float) -> float:
    return float((1 + (np.abs(boot - boot.mean()) >= abs(obs)).sum()) / (len(boot) + 1))


def widened_t_interval(
    est: float,
    boot,
    sd_placebo: float,
    n_placebo: int,
    n_clusters: int,
    level: float = FAMILY_LEVEL,
) -> tuple[float, float]:
    """Estimate +- t * s, with s^2 the bootstrap variance plus sd_placebo^2 (1 + 1/P), and t the
    quantile at `level` with Satterthwaite's degrees of freedom: P - 1 for the placebo part, the number
    of clusters - 1 for the bootstrap part (pilot_amendment_8.md)."""
    v_boot = float(np.var(np.asarray(boot, dtype=float), ddof=1))
    v_plac = float(sd_placebo) ** 2 * (1 + 1 / n_placebo)
    v = v_boot + v_plac
    if v == 0:
        return float(est), float(est)
    df = v**2 / (v_plac**2 / (n_placebo - 1) + v_boot**2 / (n_clusters - 1))
    half = float(student_t.ppf(1 - (1 - level) / 2, df)) * math.sqrt(v)
    return float(est) - half, float(est) + half


def decide_interval(lo: float, hi: float, margin: float) -> str:
    """Section 3.8 with a fixed margin: inside it, wholly beyond it, or undecided."""
    if -margin < lo and hi < margin:
        return "inside"
    return "above" if lo > margin else "below" if hi < -margin else "undecided"


def calibrate(theta: float, placebo, on: bool = True) -> float:
    """A contrast minus the mean of its placebo contrasts (section 3.8), or unchanged if on is False."""
    return float(theta) - float(np.mean(placebo)) if on else float(theta)


def decide_margin_t(
    theta: float,
    b: float,
    theta_boot,
    b_boot,
    placebo,
    calibrated: bool,
    delta: float,
    n_clusters: int,
    level: float = FAMILY_LEVEL,
) -> str:
    """Section 3.8 after Amendment 8: is theta within delta * b of zero ("inside"), beyond it ("above",
    "below") or undecided? Each of theta - delta * b and theta + delta * b is read from its estimate +- t * s
    (widened_t_interval) with the spread of the P placebo contrasts; calibrated, the placebo mean is first
    taken off theta. theta_boot and b_boot are joint bootstrap draws, so the margin's uncertainty is in s.
    """
    placebo = np.asarray(placebo, dtype=float)
    sd, theta = float(placebo.std(ddof=1)), calibrate(theta, placebo, calibrated)
    theta_boot = np.asarray(theta_boot, dtype=float)
    b_boot = np.asarray(b_boot, dtype=float)
    side = {}
    for sign in (-1, 1):
        est, boot = theta + sign * delta * b, theta_boot + sign * delta * b_boot
        lo, hi = widened_t_interval(est, boot, sd, len(placebo), n_clusters, level)
        side[sign] = "below" if hi < 0 else "above" if lo > 0 else "undecided"
    if side[-1] == "below" and side[1] == "above":
        return "inside"
    if side[-1] == "above":
        return "above"
    return "below" if side[1] == "below" else "undecided"


def exact_interval(k: int, n: int, level: float = 0.95) -> tuple[float, float]:
    """Clopper-Pearson interval of a rate of k in n."""
    a = (1 - level) / 2
    lo = 0.0 if k == 0 else float(beta.ppf(a, k, n - k + 1))
    hi = 1.0 if k == n else float(beta.ppf(1 - a, k + 1, n - k))
    return lo, hi


def tost_p(boot: np.ndarray, margin: float) -> float:
    """Equivalence p-value: larger of the two one-sided bootstrap p-values."""
    b = len(boot) + 1
    low, high = (1 + (boot <= -margin).sum()) / b, (1 + (boot >= margin).sum()) / b
    return float(max(low, high))


def decide(boot: np.ndarray, level: float = FAMILY_LEVEL) -> str:
    """Where the percentile interval of a contrast lies against zero."""
    lo, hi = np.quantile(boot, [(1 - level) / 2, (1 + level) / 2])
    return "below" if hi < 0 else "above" if lo > 0 else "undecided"


def decide_margin(
    theta: np.ndarray, b: np.ndarray, delta: float, level: float = FAMILY_LEVEL
) -> str:
    """Is theta within delta * b of zero ("inside"), beyond it ("above", "below") or undecided?
    theta and b are joint bootstrap draws, so the uncertainty of the margin is included.
    """
    low = decide(theta - delta * b, level)
    high = decide(theta + delta * b, level)
    if low == "below" and high == "above":
        return "inside"
    return "above" if low == "above" else "below" if high == "below" else "undecided"


def mde(se: float, alpha: float = 0.05, power: float = 0.8) -> float:
    """Smallest true effect that a two-sided test at alpha detects with this power."""
    return float((norm.ppf(1 - alpha / 2) + norm.ppf(power)) * se)


def tost_power(se: float, margin: float, alpha: float = 0.05) -> float:
    """Power of the equivalence test when the true difference is zero (normal approximation)."""
    return float(max(2 * norm.cdf(margin / se - norm.ppf(1 - alpha)) - 1, 0.0))
