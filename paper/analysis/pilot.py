"""Blinded pilot (pilot_plan.md): standard errors of the four contrasts on the discovery screen.

Only standard errors leave this script. The contrasts stay in memory and are never returned,
printed, plotted or saved. Run from the repo root: uv run python paper/analysis/pilot.py
Writes paper/analysis/pilot.json.
"""

import json
import time
from pathlib import Path

import numpy as np
import pandas as pd
import provenance as pv
from graph_premise import ASPECTS, CUT, GAF, MIN_J, PHENOTYPE, PREPRINT, TOP_K

from deltaaudit.data.go_graph import target_nodes
from deltaaudit.eval.metrics import target_mask
from deltaaudit.eval.stats import go_clusters

DS, SEED, N_FOLDS, REPEATS, N_NULL, N_DRAWS, B = (
    "replogle_k562", 20261203, 5, 5, 10, 2, 10_000,
)  # fmt: skip


def load(ds: str) -> dict:
    d = Path("data/processed") / ds
    meta = pd.read_parquet(d / "meta.parquet").set_index("condition", drop=False)
    meta = meta[~meta["is_double"]]
    nodes = target_nodes(meta)
    cond = {t[0]: c for c, t in zip(meta["condition"], meta["targets"], strict=True)}
    delta = pd.read_parquet(d / "delta.parquet").loc[[cond[n] for n in nodes]]
    symbols = pd.read_parquet(d / "genes.parquet")["gene_symbol"].to_numpy()
    rows, syn = pv.read_rows(GAF, ASPECTS)
    ann = pv.by_node(nodes, rows, syn)
    full = pv.sets_where(ann, lambda r: True)
    return {
        "nodes": nodes, "y": delta.to_numpy(np.float64), "ann": ann, "full": full,
        "keep": ~target_mask([[n] for n in nodes], symbols),
        "labels": go_clusters(full, CUT),
        "n_cells": meta.set_index("condition").loc[[cond[n] for n in nodes], "n_cells"].to_numpy(float),
    }  # fmt: skip


def se(d: np.ndarray, labels: np.ndarray) -> float:
    """The only thing that is allowed to leave a contrast: its cluster-bootstrap SE."""
    return float(pv.cluster_means(d, labels, B, SEED).std(ddof=1))


def main() -> None:
    t0, w = time.time(), load(DS)
    y, keep, labels, full, ann = w["y"], w["keep"], w["labels"], w["full"], w["ann"]
    n = len(y)
    counts = np.array([len(s) for s in full])
    strata = np.searchsorted(np.quantile(counts, [0.2, 0.4, 0.6, 0.8]), counts)
    perms = [
        pv.permute_within(strata, np.random.default_rng([SEED, i]))
        for i in range(N_NULL)
    ]
    folds = []
    for r in range(REPEATS):
        rng = np.random.default_rng([SEED, 100 + r])
        cd = pv.cluster_folds(labels, N_FOLDS, rng)
        folds.append((pv.random_folds(np.bincount(cd), rng), cd))

    def benefit(sets, fold):
        return pv.benefit(pv.similarity(sets), y, keep, fold, perms, TOP_K, MIN_J)

    # RQ1: cluster-disjoint against random folds of the same sizes
    s = pv.similarity(full)
    rnd = [pv.benefit(s, y, keep, f, perms, TOP_K, MIN_J) for f, _ in folds]
    cdb = [pv.benefit(s, y, keep, f, perms, TOP_K, MIN_J) for _, f in folds]
    b_rand = np.mean(rnd, axis=0)
    d1 = np.mean(cdb, axis=0) - 0.5 * b_rand
    print(f"RQ1 done {time.time() - t0:.0f} s", flush=True)

    # RQ2 and RQ3: a restriction against the matched random removal, same folds
    def contrast(kept_sets, eligible):
        lost = counts - np.array([len(x) for x in kept_sets])
        diffs = []
        for r, (f, _) in enumerate(folds):
            rng = np.random.default_rng([SEED, 200 + r])
            restricted = benefit(kept_sets, f)
            control = [
                benefit(pv.remove_random(full, lost, rng, eligible), f)
                for _ in range(N_DRAWS)
            ]
            diffs.append(restricted - np.mean(control, axis=0))
        return np.mean(diffs, axis=0), int((lost > 0).sum())

    first = PREPRINT[DS][1]
    dated = pv.sets_where(ann, lambda r: r[1] is None or r[1] < first)
    d2, n2 = contrast(dated, pv.sets_where(ann, lambda r: r[1] is not None))
    print(f"RQ2 done {time.time() - t0:.0f} s", flush=True)
    no_pheno = pv.sets_where(ann, lambda r: r[0] not in PHENOTYPE)
    d3, n3 = contrast(no_pheno, None)
    print(f"RQ3 done {time.time() - t0:.0f} s", flush=True)

    # RQ4: slope of the gene-level benefit on log2(1 + annotations)
    x = np.log2(1 + counts)
    effect = np.sqrt(((y - y.mean(axis=0)) ** 2).mean(axis=1))
    cov = np.column_stack([np.ones(n), x, np.log(effect), np.log(w["n_cells"]), s.max(axis=1)])  # fmt: skip
    spread = float(np.quantile(x, 0.9) - np.quantile(x, 0.1))
    se4 = float(pv.cluster_slopes(cov[:, :2], b_rand, labels, B, SEED)[:, 1].std())
    se4a = float(pv.cluster_slopes(cov, b_rand, labels, B, SEED)[:, 1].std())

    level = float(b_rand.mean())
    margins = {"5pct": 0.05 * level, "10pct": 0.10 * level}
    ses = {"RQ1": se(d1, labels), "RQ2": se(d2, labels), "RQ3": se(d3, labels)}
    power = {
        q: {k: round(pv.tost_power(ses[q], m), 3) for k, m in margins.items()}
        for q in ("RQ2", "RQ3")
    }
    chosen = {q: "5pct" if power[q]["5pct"] >= 0.9 else "10pct" for q in power}
    out = {
        "plan": "pilot_plan.md", "screen": DS, "n_genes": n, "n_clusters": int(len(np.unique(labels))),
        "settings": {"k": TOP_K, "min_jaccard": MIN_J, "folds": N_FOLDS, "repeats": REPEATS, "null_draws": N_NULL, "matched_draws": N_DRAWS * REPEATS, "bootstrap": B},
        "random_split": {"benefit": round(level, 4), "se": round(se(b_rand, labels), 4)},
        "se": {k: round(v, 5) for k, v in ses.items()} | {"RQ4_slope": round(se4, 5), "RQ4_slope_adjusted": round(se4a, 5)},
        "genes_with_removed_terms": {"RQ2": n2, "RQ3": n3},
        "rq1_detectable_distance_from_half": round(pv.mde(ses["RQ1"]) / level, 3),
        "rq4_detectable_benefit_difference_p10_p90": round(pv.mde(se4a) * spread, 4),
        "margins": {k: round(v, 4) for k, v in margins.items()}, "tost_power_at_zero": power, "chosen_margin": chosen,
        "seconds": round(time.time() - t0),
    }  # fmt: skip
    Path("paper/analysis/pilot.json").write_text(json.dumps(out, indent=1) + "\n")
    print(json.dumps(out, indent=1))


if __name__ == "__main__":
    main()
