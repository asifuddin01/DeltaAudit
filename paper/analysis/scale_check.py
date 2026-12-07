"""Does the design hold on the z-normalized scale of the confirmatory screens? (Amendment 9)

Discovery screen only. The pilot's quantities on GEARS's log-normalized responses and on the
authors' gem-group z-normalized pseudobulk of the same 1,070 genes, with the same folds,
permutations and draws. Only the benefit B (not a contrast; its log value is public) and standard
errors leave this script; the contrasts stay in memory, as in the pilot.
Run on the Mac from the repo root:
  PYTHONPATH=src:paper/analysis .venv/bin/python paper/analysis/scale_check.py
Writes paper/analysis/scale_check.json.
"""

import json
import time
from pathlib import Path

import anndata as ad
import numpy as np
import pandas as pd
import provenance as pv
import screens as sc
from graph_premise import MIN_J, PHENOTYPE, PREPRINT, TOP_K
from pilot import DS, N_DRAWS, N_FOLDS, N_NULL, REPEATS, SEED, B, load, se

from deltaaudit.eval.metrics import target_mask

BULK = Path("data/raw/replogle_k562_essential_bulk/K562_essential_normalized_bulk_01/K562_essential_normalized_bulk_01.h5ad")  # fmt: skip
OUT = Path(__file__).with_name("scale_check.json")
DELTA, RATIO = 0.05, 1.25  # margin share of B (section 3.8); rule 4 of Amendment 9


def z_responses(nodes: list[str]) -> tuple[np.ndarray, np.ndarray, dict]:
    """The authors' z-normalized rows of the discovery genes, over their finite measured genes."""
    a = ad.read_h5ad(BULK, backed="r")
    obs = a.obs.copy()
    labels = obs.index.astype(str).to_numpy()
    genes = np.array([sc.parse_label(x)[0] for x in labels])
    ok = sc.strong(obs)
    strong_genes = set(genes[ok & ~np.array([sc.is_control(x) for x in labels])])
    rows = sc.rows_for_nodes(
        genes, ok, obs["num_cells_filtered"].to_numpy(float), nodes
    )
    order = np.argsort(rows)
    x = np.empty((len(rows), a.n_vars))
    x[order] = np.asarray(a.X[np.sort(rows)], dtype=np.float64)
    symbols = a.var["gene_name"].astype(str).to_numpy()
    cols = sc.finite_columns(x)
    info = {
        "strong_perturbations": len(strong_genes), "measured_genes": int(a.n_vars),
        "measured_genes_dropped_not_finite": int((~cols).sum()),
        "genes_with_several_strong_rows": int(pd.Series(genes[ok]).duplicated().sum()),
    }  # fmt: skip
    return x[:, cols], symbols[cols], info


def numbers(y, keep, w, folds, perms) -> dict:
    """The pilot's benefit and standard errors (pilot.py, main) for one response matrix."""
    ann, full, labels, n = w["ann"], w["full"], w["labels"], len(y)
    counts = np.array([len(s) for s in full])
    s = pv.similarity(full)
    rnd = [pv.benefit(s, y, keep, f, perms, TOP_K, MIN_J) for f, _ in folds]
    cdb = [pv.benefit(s, y, keep, f, perms, TOP_K, MIN_J) for _, f in folds]
    b_rand = np.mean(rnd, axis=0)
    d1 = np.mean(cdb, axis=0) - 0.5 * b_rand

    def contrast(kept_sets, eligible):
        lost = counts - np.array([len(x) for x in kept_sets])
        diffs = []
        for r, (f, _) in enumerate(folds):
            rng = np.random.default_rng([SEED, 200 + r])
            restricted = pv.benefit(
                pv.similarity(kept_sets), y, keep, f, perms, TOP_K, MIN_J
            )
            control = [
                pv.benefit(
                    pv.similarity(pv.remove_random(full, lost, rng, eligible)),
                    y, keep, f, perms, TOP_K, MIN_J,
                )  # fmt: skip
                for _ in range(N_DRAWS)
            ]
            diffs.append(restricted - np.mean(control, axis=0))
        return np.mean(diffs, axis=0)

    first = PREPRINT[DS][1]
    dated = pv.sets_where(ann, lambda r: r[1] is None or r[1] < first)
    d2 = contrast(dated, pv.sets_where(ann, lambda r: r[1] is not None))
    d3 = contrast(pv.sets_where(ann, lambda r: r[0] not in PHENOTYPE), None)
    x = np.log2(1 + counts)
    effect = np.sqrt(((y - y.mean(axis=0)) ** 2).mean(axis=1))
    cov = np.column_stack([np.ones(n), x, np.log(effect), np.log(w["n_cells"]), s.max(axis=1)])  # fmt: skip
    level = float(b_rand.mean())
    margin = DELTA * level
    ses = {
        "RQ1": se(d1, labels),
        "RQ2_second_dating": se(d2, labels),
        "RQ3": se(d3, labels),
    }
    ses["RQ4_slope"] = float(
        pv.cluster_slopes(cov[:, :2], b_rand, labels, B, SEED)[:, 1].std()
    )
    ses["RQ4_slope_adjusted"] = float(
        pv.cluster_slopes(cov, b_rand, labels, B, SEED)[:, 1].std()
    )
    boot = pv.cluster_means(b_rand, labels, B, SEED)
    return {
        "benefit": round(level, 4), "benefit_se": round(float(boot.std(ddof=1)), 4),
        "benefit_95": [round(float(v), 4) for v in np.quantile(boot, [0.025, 0.975])],
        "margin": round(margin, 4), "se": {k: round(v, 5) for k, v in ses.items()},
        "se_over_margin": {k: round(v / margin, 4) for k, v in ses.items() if not k.startswith("RQ4")},
    }  # fmt: skip


def main() -> None:
    t0, w = time.time(), load(DS)
    nodes, labels = w["nodes"], w["labels"]
    counts = np.array([len(s) for s in w["full"]])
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
    y_z, symbols_z, info = z_responses(nodes)
    keep_z = ~target_mask([[n] for n in nodes], symbols_z)
    out = {"amendment": "pilot_amendment_9.md", "screen": DS, "n_genes": len(nodes),
           "n_clusters": int(len(np.unique(labels))), "z_file": info}  # fmt: skip
    out["log"] = numbers(w["y"], w["keep"], w, folds, perms)
    print(f"log scale done {time.time() - t0:.0f} s", flush=True)
    out["z"] = numbers(y_z, keep_z, w, folds, perms)
    print(f"z scale done {time.time() - t0:.0f} s", flush=True)
    ratio = {k: round(out["z"]["se_over_margin"][k] / out["log"]["se_over_margin"][k], 3)
             for k in out["z"]["se_over_margin"]}  # fmt: skip
    out["z_over_log_se_over_margin"] = ratio
    out["holds"] = {
        "benefit_interval_excludes_zero": out["z"]["benefit_95"][0] > 0,
        "rq2_rq3_precision_within_ratio": {k: v <= RATIO for k, v in ratio.items() if k != "RQ1"},
    }  # fmt: skip
    out["seconds"] = round(time.time() - t0)
    OUT.write_text(json.dumps(out, indent=1) + "\n")
    print(json.dumps(out, indent=1))


if __name__ == "__main__":
    main()
