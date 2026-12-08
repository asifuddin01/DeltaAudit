"""Positive and negative controls of the tests (pilot_plan.md PC1 to PC3, pilot_amendment_1.md PC4,
pilot_amendment_4.md PC5, pilot_amendment_5.md PC6, pilot_amendment_7.md PC7,
pilot_amendment_8.md PC8).

PC1 and PC4 use synthetic responses with a known structure. PC2, PC3 and PC5 use the real discovery
responses with planted terms, or with removals whose flags are random or whole random papers. No contrast
of the study is computed: PC2 compares two planted graphs, PC3 and PC5 placebo restrictions with controls.
Run from the repo root: uv run python paper/analysis/positive_controls.py PC1 [PC2 ... PC7]
Writes paper/analysis/controls/PC*.json and skips cells that are already there.
"""

import json
import sys
import time
from collections import Counter, defaultdict
from pathlib import Path

import numpy as np
import provenance as pv
from graph_premise import MIN_J, PHENOTYPE, PREPRINT, TOP_K
from pilot import DS, N_FOLDS, SEED, load

OUT = Path("paper/analysis/controls")
REPEATS, N_NULL, B, ALPHA = 3, 5, 2000, 0.05
N_RESP, MIXES = 100, (0.0, 0.1, 0.12, 0.15, 0.25, 0.5, 0.75, 1.0)


def setup(w: dict, offset: int, labels=None, strata=None):
    """Null relabellings and fold repeats of one replicate."""
    labels = w["labels"] if labels is None else labels
    if strata is None:
        counts = np.array([len(s) for s in w["full"]])
        strata = np.searchsorted(np.quantile(counts, [0.2, 0.4, 0.6, 0.8]), counts)
    perms = [pv.permute_within(strata, np.random.default_rng([SEED, offset + i])) for i in range(N_NULL)]  # fmt: skip
    folds = []
    for r in range(REPEATS):
        rng = np.random.default_rng([SEED, offset + 100 + r])
        cd = pv.cluster_folds(labels, N_FOLDS, rng)
        folds.append((pv.random_folds(np.bincount(cd), rng), cd))
    return perms, folds


def designs(s, y, keep, folds, perms) -> tuple[np.ndarray, np.ndarray]:
    """Per-gene benefit under random and cluster-disjoint folds."""

    def mean(which):
        return np.mean([pv.benefit(s, y, keep, f[which], perms, TOP_K, MIN_J) for f in folds], axis=0)  # fmt: skip

    return mean(0), mean(1)


def interval(d, labels, seed) -> tuple[float, float, float]:
    boot = pv.cluster_means(d, labels, B, seed)
    lo, hi = np.quantile(boot, [0.025, 0.975])
    return float(lo), float(hi), float(boot.std(ddof=1))


def label_of(lo: float, hi: float) -> str:
    return "below" if hi < 0 else "above" if lo > 0 else "undecided"


def synthetic(w: dict, mix: float):
    """Responses y = chol @ noise + sigma * noise with covariance mix * cluster + (1 - mix) * Jaccard,
    and the sigma that gives the observed level of skill under a random split."""
    labels, n = w["labels"], len(w["y"])
    s = pv.similarity(w["full"])
    same = (labels[:, None] == labels[None]).astype(float)
    chol = np.linalg.cholesky(mix * same + (1 - mix) * (s + np.eye(n)) + 1e-6 * np.eye(n))  # fmt: skip
    target = json.loads(Path("paper/analysis/pilot.json").read_text())["random_split"]["benefit"]  # fmt: skip
    keep, folds = np.ones((n, N_RESP), bool), setup(w, 1000)[1]

    def draw(rng, sigma):
        return chol @ rng.normal(size=(n, N_RESP)) + sigma * rng.normal(size=(n, N_RESP))  # fmt: skip

    lo, hi = 0.0, 8.0
    for _ in range(8):
        mid = (lo + hi) / 2
        lvl = pv.skill(s, draw(np.random.default_rng([SEED, 7]), mid), keep, folds[0][0], TOP_K, MIN_J).mean()  # fmt: skip
        lo, hi = (mid, hi) if lvl > target else (lo, mid)
    return s, draw, (lo + hi) / 2, keep


def save(name: str, out: dict) -> None:
    OUT.mkdir(exist_ok=True)
    (OUT / f"{name}.json").write_text(json.dumps(out, indent=1) + "\n")


def done(name: str) -> dict:
    p = OUT / f"{name}.json"
    return json.loads(p.read_text()) if p.exists() else {}


def pc1(w: dict, n_reps: int = 60) -> None:
    """Known retention: coverage of the interval and rate of wrong decisions around one half."""
    out = {"n_reps": n_reps, "per_mixture": done("PC1").get("per_mixture", {})}
    for mix in MIXES:
        if str(mix) in out["per_mixture"]:
            continue
        s, draw, sigma, keep = synthetic(w, mix)
        rows = []
        for rep in range(n_reps):
            perms, folds = setup(w, 2000 + 10 * rep)
            y = draw(np.random.default_rng([SEED, 3000 + rep]), sigma)
            rnd, cd = designs(s, y, keep, folds, perms)
            d = cd - 0.5 * rnd
            lo, hi, sd = interval(d, w["labels"], rep)
            rows.append((rnd.mean(), cd.mean(), d.mean(), lo, hi, sd))
        r = np.array(rows)
        theta = r[:, 2].mean()
        dec = [label_of(a, b) for a, b in r[:, 3:5]]
        out["per_mixture"][str(mix)] = {
            "noise_sigma": round(sigma, 2), "random_benefit": round(float(r[:, 0].mean()), 4),
            "true_retained_share": round(float(r[:, 1].mean() / r[:, 0].mean()), 3), "true_contrast": round(float(theta), 4),
            "ci_coverage": round(float(np.mean((r[:, 3] <= theta) & (theta <= r[:, 4]))), 3),
            "mean_bootstrap_se": round(float(r[:, 5].mean()), 5), "sd_over_replicates": round(float(r[:, 2].std(ddof=1)), 5),
            "decisions": {k: round(dec.count(k) / n_reps, 3) for k in ("below", "undecided", "above")},
        }  # fmt: skip
        save("PC1", out)
        print("PC1", mix, out["per_mixture"][str(mix)], flush=True)


def planted(base: pv.Sets, similar, frac: float, m: int, rng) -> pv.Sets:
    """Add m shared terms to a fraction of genes, each with three partners: the most response-similar
    ones (hindsight), or random ones (placebo, similar=None)."""
    n, sets = len(base), [set(s) for s in base]
    for i in rng.choice(n, round(frac * n), replace=False):
        partners = rng.choice(np.delete(np.arange(n), i), 3, replace=False) if similar is None else similar[i]  # fmt: skip
        for j in (i, *partners):
            sets[j] |= {f"PLANT:{i}:{k}" for k in range(m)}
    return sets


def response_similar(y) -> np.ndarray:
    """The three genes whose responses are most similar to each gene's (hindsight: made from the outcome)."""
    z = y - y.mean(axis=0)
    z /= np.linalg.norm(z, axis=1, keepdims=True)
    c = z @ z.T
    np.fill_diagonal(c, -np.inf)
    return np.argsort(-c, axis=1)[:, :3]


def pc6(w: dict, n_reps: int = 20, margin: float = 0.0, n_draws: int = 10) -> None:
    """Planted hindsight, all labelled late, against its matched control F (pilot_amendment_5.md)."""
    y, keep, labels = w["y"], w["keep"], w["labels"]
    base = pv.sets_where(w["ann"], lambda r: r[1] is None or r[1] < PREPRINT[DS][1])
    similar, block = response_similar(y), done("PC5")["per_case"]["RQ2"]["F"]
    sd = block["sd_over_replicates"]
    bias = block["mean_difference"] if block["share_of_margin"] > 0.1 else 0.0
    out = done("PC6") or {"n_reps": n_reps, "n_draws": n_draws, "margin": margin, "widening_sd": sd, "calibrated_by": bias, "per_cell": {}}  # fmt: skip
    for frac in (0.05, 0.2, 0.4):
        for m in (1, 3, 10):
            key = f"{frac}x{m}"
            if key in out["per_cell"]:
                continue
            rows = []
            for rep in range(n_reps):
                late = planted(base, similar, frac, m, np.random.default_rng([SEED, 5000 + rep]))  # fmt: skip
                rng = np.random.default_rng([SEED, 17_000 + rep])
                perms, folds = setup(w, 6000 + 10 * rep)
                fold, perms = folds[0][0], perms[:3]

                def ben(sets, fold=fold, perms=perms):
                    return pv.benefit(pv.similarity(sets), y, keep, fold, perms, TOP_K, MIN_J)  # fmt: skip

                draws = [ben(pv.remove_matched(late, base, rng)) for _ in range(n_draws)]  # fmt: skip
                d = ben(base) - np.mean(draws, axis=0) - bias
                boot = pv.cluster_means(d, labels, B, rep)
                wide = boot + np.random.default_rng([SEED, 18_000 + rep]).normal(0, sd, B)  # fmt: skip
                lo, hi = np.quantile(wide, [0.025, 0.975])
                rows.append((d.mean(), pv.tost_p(wide, margin) < ALPHA, not (lo <= 0 <= hi), wide.std(ddof=1)))  # fmt: skip
            r = np.array(rows, float)
            out["per_cell"][key] = {
                "fraction": frac, "terms": m, "mean_difference": round(float(r[:, 0].mean()), 4), "sd_over_replicates": round(float(r[:, 0].std(ddof=1)), 4),
                "concludes_equivalent": round(float(r[:, 1].mean()), 2), "difference_detected": round(float(r[:, 2].mean()), 2), "mean_widened_se": round(float(r[:, 3].mean()), 5),
            }  # fmt: skip
            save("PC6", out)
            print("PC6", key, out["per_cell"][key], flush=True)


def pc2(w: dict, n_reps: int = 20, margin: float = 0.0) -> None:
    """Planted hindsight against the same number of terms planted at random."""
    y, keep, labels = w["y"], w["keep"], w["labels"]
    base = pv.sets_where(w["ann"], lambda r: r[1] is None or r[1] < PREPRINT[DS][1])
    similar = response_similar(y)
    out = done("PC2") or {"n_reps": n_reps, "margin": margin, "per_cell": {}}
    for frac in (0.05, 0.2, 0.4):
        for m in (1, 3, 10):
            key = f"{frac}x{m}"
            if key in out["per_cell"]:
                continue
            rows = []
            for rep in range(n_reps):
                rng = np.random.default_rng([SEED, 5000 + rep])
                perms, folds = setup(w, 6000 + 10 * rep)
                a, b = (planted(base, sim, frac, m, rng) for sim in (similar, None))
                d = designs_diff(a, b, y, keep, folds, perms)
                lo, hi, sd = interval(d, labels, rep)
                boot = pv.cluster_means(d, labels, B, rep)
                rows.append((d.mean(), pv.tost_p(boot, margin) < ALPHA, label_of(lo, hi) != "undecided", sd))  # fmt: skip
            r = np.array(rows, float)
            out["per_cell"][key] = {
                "fraction": frac, "terms": m, "mean_difference": round(float(r[:, 0].mean()), 4), "sd_over_replicates": round(float(r[:, 0].std(ddof=1)), 4),
                "concludes_equivalent": round(float(r[:, 1].mean()), 2), "difference_detected": round(float(r[:, 2].mean()), 2), "mean_bootstrap_se": round(float(r[:, 3].mean()), 5),
            }  # fmt: skip
            save("PC2", out)
            print("PC2", key, out["per_cell"][key], flush=True)


def designs_diff(a, b, y, keep, folds, perms) -> np.ndarray:
    """Per-gene difference of the random-split benefits of two graphs, averaged over the repeats."""

    def ben(sets):
        s = pv.similarity(sets)
        return np.mean([pv.benefit(s, y, keep, f, perms, TOP_K, MIN_J) for f, _ in folds], axis=0)  # fmt: skip

    return ben(a) - ben(b)


def blocks(ann: list[dict], restricted) -> tuple[dict, dict]:
    """Pairs (gene, term) by paper. Real: pairs all of whose rows are restricted, by their first paper.
    Candidates: pairs that one paper alone supports and whose rows are all kept."""
    real, cand = defaultdict(list), defaultdict(list)
    for i, d in enumerate(ann):
        for t, rs in d.items():
            flags = [restricted(r) for r in rs]
            papers = {r[1] for r in rs}
            if all(flags):
                real[min(p for p in papers if p is not None) if papers != {None} else 0].append((i, t))  # fmt: skip
            elif not any(flags) and len(papers) == 1 and None not in papers:
                cand[next(iter(papers))].append((i, t))
    return real, cand


def block_placebo(real, cand, full, rng, nearest: int = 10) -> set:
    """Pairs of random kept papers with the sizes and the term frequencies of the real blocks."""
    freq = Counter(t for s in full for t in s)

    def shape(pairs):
        return (np.log(len(pairs)), np.mean([np.log(freq[t]) for _, t in pairs]))

    keys = sorted(cand)
    table, used = np.array([shape(cand[k]) for k in keys]), np.zeros(len(keys), bool)
    flagged, real_blocks = set(), [real[k] for k in sorted(real)]
    for j in rng.permutation(len(real_blocks)):
        dist = np.abs(table - shape(real_blocks[j])).sum(axis=1)
        dist[used] = np.inf
        pick = int(rng.choice(np.argsort(dist, kind="stable")[:nearest]))
        used[pick] = True
        flagged |= set(cand[keys[pick]])
    return flagged


def control_graph(kind: str, full, kept, rng, eligible):
    """Control of a restriction: independent other terms (I, amendment 3) or matched ones (F, amendment 4)."""
    if kind == "I":
        lost = [len(a) - len(b) for a, b in zip(full, kept, strict=True)]
        return pv.remove_other(full, kept, lost, rng, eligible)
    return pv.remove_matched(full, kept, rng, eligible)


def cases(w: dict) -> dict:
    """Second dating of RQ2 and RQ3: rule that flags a row, and the terms its control may draw on."""
    cut = PREPRINT[DS][1]
    has_pmid = pv.sets_where(w["ann"], lambda r: r[1] is not None)
    return {
        "RQ2": (lambda r: r[1] is not None and r[1] >= cut, has_pmid),
        "RQ3": (lambda r: r[0] in PHENOTYPE, None),
    }


def pc5(w: dict, n_reps: int = 40, margin: float = 0.0, n_draws: int = 10) -> None:
    """Block placebo: whole random papers with the structure of the real restriction, against the
    independent control of amendment 3 (I) and the matched one of amendment 4 (F)."""
    y, keep, labels, full = w["y"], w["keep"], w["labels"], w["full"]
    out = done("PC5") or {"n_reps": n_reps, "n_draws": n_draws, "margin": margin, "per_case": {}}  # fmt: skip
    for name, (restricted, eligible) in cases(w).items():
        if name in out["per_case"]:
            continue
        real, cand = blocks(w["ann"], restricted)
        rows = {c: [] for c in "IF"}
        boots = {c: [] for c in "IF"}
        sizes = []
        for rep in range(n_reps):
            rng = np.random.default_rng([SEED, 14_000 + rep])
            perms, folds = setup(w, 15_000 + 10 * rep)
            fold, perms = folds[0][0], perms[:3]

            def ben(sets, fold=fold, perms=perms):
                return pv.benefit(pv.similarity(sets), y, keep, fold, perms, TOP_K, MIN_J)  # fmt: skip

            placebo = [set(s) for s in full]
            for i, t in block_placebo(real, cand, full, rng):
                placebo[i].discard(t)
            sizes.append(sum(len(a) - len(b) for a, b in zip(full, placebo, strict=True)))  # fmt: skip
            restricted_b = ben(placebo)
            for c in "IF":
                draws = [ben(control_graph(c, full, placebo, rng, eligible)) for _ in range(n_draws)]  # fmt: skip
                d = restricted_b - np.mean(draws, axis=0)
                boots[c].append(pv.cluster_means(d, labels, B, rep))
                rows[c].append(
                    (d.mean(), float(np.std([x.mean() for x in draws], ddof=1)))
                )
            print(f"PC5 {name} {rep} I {rows['I'][-1][0]:+.4f} F {rows['F'][-1][0]:+.4f}", flush=True)  # fmt: skip
        res = {"flagged_pairs_mean": round(float(np.mean(sizes)), 1)}
        for c in "IF":
            m = np.array([r[0] for r in rows[c]])
            eq, rej, rej_plain, se_w = [], [], [], []
            for rep in range(n_reps):
                sd = float(np.std(np.delete(m, rep), ddof=1))  # spread of the other replicates  # fmt: skip
                noise = np.random.default_rng([SEED, 16_000 + rep]).normal(0, sd, B)
                wide = boots[c][rep] + noise
                lo, hi = np.quantile(wide, [0.025, 0.975])
                lop, hip = np.quantile(boots[c][rep], [0.025, 0.975])
                eq.append(pv.tost_p(wide, margin) < ALPHA)
                rej.append(not (lo <= 0 <= hi))
                rej_plain.append(not (lop <= 0 <= hip))
                se_w.append(wide.std(ddof=1))
            res[c] = {
                "mean_difference": round(float(m.mean()), 5), "se_of_mean": round(float(m.std(ddof=1) / np.sqrt(n_reps)), 5), "sd_over_replicates": round(float(m.std(ddof=1)), 5),
                "mean_bootstrap_se": round(float(np.mean([b.std(ddof=1) for b in boots[c]])), 5), "mean_widened_se": round(float(np.mean(se_w)), 5), "mean_sd_between_draws": round(float(np.mean([r[1] for r in rows[c]])), 5),
                "concludes_equivalent": round(float(np.mean(eq)), 3), "difference_detected": round(float(np.mean(rej)), 3), "difference_detected_without_the_widening": round(float(np.mean(rej_plain)), 3),
                "share_of_margin": round(float(abs(m.mean()) / margin), 3),
            }  # fmt: skip
        out["per_case"][name] = res
        save("PC5", out)
        print("PC5", name, res, flush=True)


def matched_fraction(pairs: int, m: int, n: int) -> float:
    """Share of the n genes to plant with m terms each so that the planted pairs (4m per planted gene,
    PC6's planting) match a restriction's number of pairs (pilot_amendment_7.md), at most every gene,
    as copied_genes (deviation 1 after step 1, 2026-12-08: G3 asked for more genes than there are).
    """
    return min(1.0, round(pairs / (4 * m)) / n)


def copied_genes(pairs: int, m: int, n: int) -> int:
    """Genes to plant with m copied terms each so that the planted pairs (m per gene) match a
    restriction's number of pairs, at most every gene (pilot_amendment_8.md)."""
    return min(n, round(pairs / m))


def planted_copies(base: pv.Sets, similar, n_genes: int, m: int, rng) -> pv.Sets:
    """Copy to each of n_genes random genes m existing terms that it lacks, from its most
    response-similar genes in order, the least frequent first, ties at random
    (pilot_amendment_8.md)."""
    sets, freq = [set(s) for s in base], Counter(t for s in base for t in s)
    tie = dict(zip(sorted(freq), rng.random(len(freq)), strict=True))
    for i in rng.choice(len(base), n_genes, replace=False):
        got: list[str] = []
        for j in similar[i]:
            pool = sorted(base[j] - base[i] - set(got), key=lambda t: (freq[t], tie[t]))
            got += pool[: m - len(got)]
            if len(got) == m:
                break
        sets[i] |= set(got)
    return sets


def pc7(w: dict, n_reps: int = 20, margin: float = 0.0, n_draws: int = 10) -> None:
    """Planted hindsight of the real restriction's size, through the actual control
    (pilot_amendment_7.md)."""
    y, keep, labels, full = w["y"], w["keep"], w["labels"], w["full"]
    similar, pc5 = response_similar(y), done("PC5")["per_case"]
    out = done("PC7") or {"n_reps": n_reps, "n_draws": n_draws, "margin": margin, "per_case": {}}  # fmt: skip
    for name, (restricted, eligible) in cases(w).items():
        base = pv.sets_where(w["ann"], lambda r, f=restricted: not f(r))
        pairs = sum(len(a) - len(b) for a, b in zip(full, base, strict=True))
        block = pc5[name]["F"]
        sd = block["sd_over_replicates"]
        bias = block["mean_difference"] if block["share_of_margin"] > 0.1 else 0.0
        case = out["per_case"].setdefault(name, {"pairs": pairs, "genes": int(sum(len(a) > len(b) for a, b in zip(full, base, strict=True))), "widening_sd": sd, "calibrated_by": bias, "per_config": {}})  # fmt: skip
        for m in (1, 3, 10):
            if str(m) in case["per_config"]:
                continue
            frac, rows = matched_fraction(pairs, m, len(y)), []
            for rep in range(n_reps):
                late = planted(base, similar, frac, m, np.random.default_rng([SEED, 5000 + rep]))  # fmt: skip
                rng = np.random.default_rng([SEED, 19_000 + rep])
                perms, folds = setup(w, 6000 + 10 * rep)
                fold, perms = folds[0][0], perms[:3]

                def ben(sets, fold=fold, perms=perms):
                    return pv.benefit(pv.similarity(sets), y, keep, fold, perms, TOP_K, MIN_J)  # fmt: skip

                draws = [ben(pv.remove_matched(late, base, rng, eligible)) for _ in range(n_draws)]  # fmt: skip
                d = ben(base) - np.mean(draws, axis=0) - bias
                boot = pv.cluster_means(d, labels, B, rep)
                wide = boot + np.random.default_rng([SEED, 18_000 + rep]).normal(0, sd, B)  # fmt: skip
                lo, hi = np.quantile(wide, [0.025, 0.975])
                rows.append((d.mean(), pv.tost_p(wide, margin) < ALPHA, not (lo <= 0 <= hi), wide.std(ddof=1)))  # fmt: skip
                print(f"PC7 {name} m={m} {rep} {rows[-1][0]:+.4f}", flush=True)
            r = np.array(rows, float)
            case["per_config"][str(m)] = {
                "terms": m, "planted_genes": round(frac * len(y)), "planted_pairs": 4 * m * round(frac * len(y)),
                "mean_difference": round(float(r[:, 0].mean()), 4), "sd_over_replicates": round(float(r[:, 0].std(ddof=1)), 4),
                "share_of_margin": round(float(abs(r[:, 0].mean()) / margin), 3), "concludes_equivalent": round(float(r[:, 1].mean()), 2),
                "difference_detected": round(float(r[:, 2].mean()), 2), "mean_widened_se": round(float(r[:, 3].mean()), 5),
            }  # fmt: skip
            save("PC7", out)
            print("PC7", name, m, case["per_config"][str(m)], flush=True)


KINDS8, N_PLACEBOS = {"new": (1, 3, 10), "copied": (3, 10)}, 20


def pc8_target(rows: list, n_first: int, n_full: int, margin: float) -> int:
    """Replicates a PC8 configuration needs: n_first, or n_full if the mean of its first n_first
    planted contrasts lies beyond the margin (pilot_amendment_8.md)."""
    if len(rows) < n_first:
        return n_first
    return n_full if abs(np.mean([r[0] for r in rows[:n_first]])) > margin else n_first


def pc8_summary(rows: list, margin: float, n_first: int, n_full: int) -> dict:
    """Rates of one PC8 configuration and the rewritten G8: beyond the margin, and equivalence in at
    most 10% of n_full replicates at the decision level (pilot_amendment_8.md)."""
    est, n = np.array([r[0] for r in rows], float), len(rows)
    beyond = bool(abs(est[:n_first].mean()) > margin)
    out = {"n_reps": n, "mean_difference": round(float(est.mean()), 4), "sd_over_replicates": round(float(est.std(ddof=1)), 4), "share_of_margin": round(float(abs(est.mean()) / margin), 3), "beyond_margin": beyond}  # fmt: skip
    for col, key in ((1, "decision_t"), (2, "decision_percentile")):
        dec = [r[col] for r in rows]
        out[key] = {k: round(dec.count(k) / n, 3) for k in ("inside", "above", "below", "undecided")}  # fmt: skip
    inside = sum(r[1] == "inside" for r in rows)
    out["inside_t_exact95"] = [round(x, 3) for x in pv.exact_interval(inside, n)]
    out["equivalent_tost5_as_pc7"] = round(float(np.mean([r[3] for r in rows])), 3)
    out["difference_detected_95"] = round(float(np.mean([r[4] for r in rows])), 3)
    out["mean_half_width_t"] = round(float(np.mean([r[5] for r in rows])), 5)
    out["meets_g8"] = bool(beyond and n >= n_full and inside / n <= 0.10)
    return out


def pc8(
    w: dict, margin: float, n_first: int = 20, n_full: int = 100, n_draws: int = 10
) -> None:
    """Planted hindsight of the real restriction's size at the decision level, with new and with
    copied terms (pilot_amendment_8.md). Seeds as in PC7, so new-term replicates 0 to 19 repeat PC7's.
    """
    y, keep, labels, full = w["y"], w["keep"], w["labels"], w["full"]
    similar, pc5, level = response_similar(y), done("PC5")["per_case"], pv.FAMILY_LEVEL
    n_clusters = len(np.unique(labels))
    out = done("PC8") or {"n_first": n_first, "n_full": n_full, "n_draws": n_draws, "margin": margin, "level": level, "n_placebos": N_PLACEBOS, "n_clusters": n_clusters, "per_case": {}}  # fmt: skip
    for name, (restricted, eligible) in cases(w).items():
        base = pv.sets_where(w["ann"], lambda r, f=restricted: not f(r))
        pairs = sum(len(a) - len(b) for a, b in zip(full, base, strict=True))
        block = pc5[name]["F"]
        sd = block["sd_over_replicates"]
        bias = block["mean_difference"] if block["share_of_margin"] > 0.1 else 0.0
        case = out["per_case"].setdefault(name, {"pairs": pairs, "widening_sd": sd, "calibrated_by": bias, "per_config": {}})  # fmt: skip
        for kind, ms in KINDS8.items():
            for m in ms:
                cfg = case["per_config"].setdefault(f"{kind}:{m}", {"kind": kind, "terms": m, "rows": []})  # fmt: skip
                rows = cfg["rows"]
                while len(rows) < pc8_target(rows, n_first, n_full, margin):
                    rep = len(rows)
                    rng = np.random.default_rng([SEED, 5000 + rep])
                    if kind == "new":
                        late = planted(base, similar, matched_fraction(pairs, m, len(y)), m, rng)  # fmt: skip
                    else:
                        late = planted_copies(base, similar, copied_genes(pairs, m, len(y)), m, rng)  # fmt: skip
                    rng = np.random.default_rng([SEED, 19_000 + rep])
                    perms, folds = setup(w, 6000 + 10 * rep)
                    fold, perms = folds[0][0], perms[:3]

                    def ben(sets, fold=fold, perms=perms):
                        return pv.benefit(pv.similarity(sets), y, keep, fold, perms, TOP_K, MIN_J)  # fmt: skip

                    draws = [ben(pv.remove_matched(late, base, rng, eligible)) for _ in range(n_draws)]  # fmt: skip
                    d = ben(base) - np.mean(draws, axis=0) - bias
                    est, boot = float(d.mean()), pv.cluster_means(d, labels, B, rep)
                    lo, hi = pv.widened_t_interval(est, boot, sd, N_PLACEBOS, n_clusters, level)  # fmt: skip
                    wide = boot + np.random.default_rng([SEED, 18_000 + rep]).normal(0, sd, B)  # fmt: skip
                    plo, phi = np.quantile(wide, [(1 - level) / 2, (1 + level) / 2])
                    lo95, hi95 = np.quantile(wide, [0.025, 0.975])
                    rows.append([round(est, 6), pv.decide_interval(lo, hi, margin), pv.decide_interval(float(plo), float(phi), margin), bool(pv.tost_p(wide, margin) < ALPHA), bool(not (lo95 <= 0 <= hi95)), round((hi - lo) / 2, 6)])  # fmt: skip
                    print(
                        f"PC8 {name} {kind}:{m} {rep} {est:+.4f} {rows[-1][1]}",
                        flush=True,
                    )
                    if rep % 5 == 4:
                        save("PC8", out)
                cfg.update(pc8_summary(rows, margin, n_first, n_full))
                save("PC8", out)
                print("PC8", name, kind, m, {k: v for k, v in cfg.items() if k != "rows"}, flush=True)  # fmt: skip
        configs = case["per_config"].values()
        case["bound_share_of_margin"] = max(c["share_of_margin"] for c in configs)
        case["meets_g8"] = any(c["meets_g8"] for c in configs)
        save("PC8", out)


def pc3(
    w: dict,
    n_reps: int = 40,
    margin: float = 0.0,
    n_draws: int = 10,
    control: str = "F",
) -> None:
    """Placebo: the restrictions of RQ2 and RQ3, but the flagged terms are chosen at random. Run 3 used
    the control I (pilot_amendment_3.md), run 4 uses F (amendment 4); both are widened by the between-draw
    variance (amendment 2)."""
    y, keep, labels, full = w["y"], w["keep"], w["labels"], w["full"]
    counts = np.array([len(s) for s in full])
    dated = pv.sets_where(w["ann"], lambda r: r[1] is None or r[1] < PREPRINT[DS][1])
    no_pheno = pv.sets_where(w["ann"], lambda r: r[0] not in PHENOTYPE)
    has_pmid = pv.sets_where(w["ann"], lambda r: r[1] is not None)
    which = {"RQ2": (dated, has_pmid), "RQ3": (no_pheno, None)}
    out = done("PC3") or {
        "n_reps": n_reps,
        "n_draws": n_draws,
        "control": control,
        "margin": margin,
        "per_case": {},
    }
    for name, (kept, eligible) in which.items():
        if name in out["per_case"]:
            continue
        lost = counts - np.array([len(s) for s in kept])
        rows = []
        for rep in range(n_reps):
            rng = np.random.default_rng([SEED, 8000 + rep])
            perms, folds = setup(w, 9000 + 10 * rep)
            fold, perms = (
                folds[0][0],
                perms[:3],
            )  # one repeat of the folds, three null draws

            def ben(sets, fold=fold, perms=perms):
                return pv.benefit(
                    pv.similarity(sets), y, keep, fold, perms, TOP_K, MIN_J
                )

            flagged_sets = pv.remove_random(full, lost, rng, eligible)
            flagged = ben(flagged_sets)

            controls = [ben(control_graph(control, full, flagged_sets, rng, eligible)) for _ in range(n_draws)]  # fmt: skip
            d = flagged - np.mean(controls, axis=0)
            sd_draws = float(np.std([c.mean() for c in controls], ddof=1))
            plain = pv.cluster_means(d, labels, B, rep)
            boot = pv.widen(plain, sd_draws, n_draws, rep)
            lo, hi = np.quantile(boot, [0.025, 0.975])
            lop, hip = np.quantile(plain, [0.025, 0.975])
            rows.append((d.mean(), pv.tost_p(boot, margin) < ALPHA, not (lo <= 0 <= hi), boot.std(ddof=1), plain.std(ddof=1), sd_draws, not (lop <= 0 <= hip)))  # fmt: skip
        r = np.array(rows, float)
        out["per_case"][name] = {
            "affected_genes": int((lost > 0).sum()), "mean_difference": round(float(r[:, 0].mean()), 5), "sd_over_replicates": round(float(r[:, 0].std(ddof=1)), 5),
            "mean_bootstrap_se": round(float(r[:, 4].mean()), 5), "mean_widened_se": round(float(r[:, 3].mean()), 5), "mean_sd_between_draws": round(float(r[:, 5].mean()), 5),
            "concludes_equivalent": round(float(r[:, 1].mean()), 3), "difference_detected": round(float(r[:, 2].mean()), 3), "difference_detected_without_the_widening": round(float(r[:, 6].mean()), 3),
        }  # fmt: skip
        save("PC3", out)
        print("PC3", name, out["per_case"][name], flush=True)


def pc4(w: dict, n_reps: int = 40) -> None:
    """Planted duplicates of test genes in the training data (mix 0.5 world of PC1)."""
    labels, n = w["labels"], len(w["y"])
    s, draw, sigma, keep0 = synthetic(w, 0.5)
    counts = np.array([len(x) for x in w["full"]])
    strata = np.searchsorted(np.quantile(counts, [0.2, 0.4, 0.6, 0.8]), counts)
    out = done("PC4") or {"n_reps": n_reps, "per_fraction": {}}
    for frac in (0.1, 0.3):
        if str(frac) in out["per_fraction"]:
            continue
        rows = []
        for rep in range(n_reps):
            rng = np.random.default_rng([SEED, 10_000 + rep])
            y = draw(np.random.default_rng([SEED, 3000 + rep]), sigma)
            dup = rng.choice(n, round(frac * n), replace=False)
            y_dup = y[dup] + 0.5 * y[dup].std(axis=1, keepdims=True) * rng.normal(size=(len(dup), N_RESP))  # fmt: skip
            idx = np.r_[np.arange(n), dup]
            s_ext = s[np.ix_(idx, idx)]
            s_ext[dup, np.arange(n, n + len(dup))] = 1.0
            s_ext[np.arange(n, n + len(dup)), dup] = 1.0
            np.fill_diagonal(s_ext, 0.0)
            lab_ext, st_ext = labels[idx], strata[idx]
            perms, folds = setup(w, 11_000 + 10 * rep, lab_ext, st_ext)
            y_ext, keep = np.vstack([y, y_dup]), np.ones((n + len(dup), N_RESP), bool)
            rnd1, cd1 = designs(s_ext, y_ext, keep, folds, perms)
            p_base = [pv.permute_within(strata, np.random.default_rng([SEED, 12_000 + 10 * rep + i])) for i in range(N_NULL)]  # fmt: skip
            folds0 = [(a[:n], b[:n]) for a, b in folds]
            rnd0, cd0 = designs(s, y, keep0, folds0, p_base)
            dd = (cd1[:n] - 0.5 * rnd1[:n]) - (cd0 - 0.5 * rnd0)
            lo, hi, _ = interval(dd, labels, rep)
            rows.append((rnd1[:n].mean() - rnd0.mean(), cd1[:n].mean() - cd0.mean(), dd.mean(), hi < 0))  # fmt: skip
        r = np.array(rows, float)
        out["per_fraction"][str(frac)] = {
            "random_benefit_change": round(float(r[:, 0].mean()), 4), "cluster_disjoint_benefit_change": round(float(r[:, 1].mean()), 4),
            "contrast_change": round(float(r[:, 2].mean()), 4), "detected": round(float(r[:, 3].mean()), 3),
        }  # fmt: skip
        save("PC4", out)
        print("PC4", frac, out["per_fraction"][str(frac)], flush=True)


def main() -> None:
    t0, w = time.time(), load(DS)
    pilot = json.loads(Path("paper/analysis/pilot.json").read_text())
    margin = pilot["margins"][pilot["chosen_margin"]["RQ2"]]
    which = sys.argv[1:] or ["PC1", "PC2", "PC3", "PC4", "PC5"]
    for name in which:
        {"PC1": pc1, "PC2": lambda x: pc2(x, margin=margin), "PC3": lambda x: pc3(x, margin=margin), "PC4": pc4, "PC5": lambda x: pc5(x, margin=margin), "PC6": lambda x: pc6(x, margin=margin), "PC7": lambda x: pc7(x, margin=margin), "PC8": lambda x: pc8(x, margin=margin)}[name](w)  # fmt: skip
        print(name, "finished after", round(time.time() - t0), "s", flush=True)


if __name__ == "__main__":
    main()
