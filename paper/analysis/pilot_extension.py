"""Blinded extension of the pilot (pilot_amendment_1.md, E1 to E4).

As in pilot.py, the RQ1 contrast stays in memory; only standard errors leave.
Run from the repo root: uv run python paper/analysis/pilot_extension.py
Writes paper/analysis/pilot_extension.json.
"""

import json
import time
from pathlib import Path

import numpy as np
import provenance as pv
from graph_premise import MIN_J, TOP_K
from pilot import DS, N_FOLDS, N_NULL, SEED, load, se

CLUSTERS, SUBSAMPLES = (273, 357, 450, 600), {0.5: 50, 0.75: 50}


def main() -> None:
    t0, w = time.time(), load(DS)
    pilot = json.loads(Path("paper/analysis/pilot.json").read_text())
    level = pilot["random_split"]["benefit"]
    y, keep, labels = w["y"], w["keep"], w["labels"]
    counts = np.array([len(x) for x in w["full"]])
    strata = np.searchsorted(np.quantile(counts, [0.2, 0.4, 0.6, 0.8]), counts)
    perms = [pv.permute_within(strata, np.random.default_rng([SEED, i])) for i in range(N_NULL)]  # fmt: skip
    s = pv.similarity(w["full"])

    def one_repeat(r: int) -> np.ndarray:
        rng = np.random.default_rng([SEED, 100 + r])
        cd = pv.cluster_folds(labels, N_FOLDS, rng)
        f = pv.random_folds(np.bincount(cd), rng)
        b_cd, b_rnd = (pv.benefit(s, y, keep, g, perms, TOP_K, MIN_J) for g in (cd, f))
        return b_cd - 0.5 * b_rnd

    per_repeat = []
    for r in range(20):
        per_repeat.append(one_repeat(r))
        print(f"repeat {r + 1} of 20, {time.time() - t0:.0f} s", flush=True)
    per_repeat = np.array(per_repeat)
    ses = {str(k): se(per_repeat[:k].mean(axis=0), labels) for k in (5, 20)}

    d20, unique = per_repeat.mean(axis=0), np.unique(labels)
    draws = []  # (share of clusters, effective number of clusters, standard error)
    for q, n_draws in SUBSAMPLES.items():
        rng = np.random.default_rng([SEED, int(1000 * q)])
        for _ in range(n_draws):
            m = np.isin(
                labels, rng.choice(unique, round(q * len(unique)), replace=False)
            )
            size = np.unique(labels[m], return_counts=True)[1]
            draws.append((q, size.sum() ** 2 / (size**2).sum(), se(d20[m], labels[m])))
    arr = np.array(draws)
    sub = {}
    for q in SUBSAMPLES:
        v = arr[arr[:, 0] == q, 2]
        sub[str(q)] = {"mean_se": float(v.mean()), "rms_se": float(np.sqrt((v**2).mean())), "ratio_rms_to_sqrt_law": float(np.sqrt((v**2).mean()) / (ses["20"] / np.sqrt(q)))}  # fmt: skip
    slope = float(
        np.polyfit(np.log(arr[:, 1]), np.log(arr[:, 2]), 1)[0]
    )  # -0.5 if the SE follows the effective number

    plan = []
    for nc in CLUSTERS:
        one = ses["20"] * np.sqrt(len(unique) / nc)
        plan.append({"clusters": nc, "one_screen": round(pv.mde(one) / level, 3)} | {
            f"four_screens_rho_{rho}": round(pv.mde(one * np.sqrt((1 + 3 * rho) / 4)) / level, 3) for rho in (0, 0.5, 1)})  # fmt: skip
    n = pilot["n_genes"]
    loss = {q: {"affected_share": round(pilot["genes_with_removed_terms"][q] / n, 3), "max_attainable_loss": round(pilot["genes_with_removed_terms"][q] / n * level, 4),
                "ratio_to_margin": round(pilot["genes_with_removed_terms"][q] / n * level / pilot["margins"]["5pct"], 1)} for q in ("RQ2", "RQ3")}  # fmt: skip
    out = {"plan": "pilot_amendment_1.md", "screen": DS, "level": level, "n_clusters": int(len(unique)),
           "rq1_se_by_repeats": {k: round(v, 5) for k, v in ses.items()}, "rq1_se_pilot": pilot["se"]["RQ1"],
           "rq1_detectable_distance_by_repeats": {k: round(pv.mde(v) / level, 3) for k, v in ses.items()},
           "cluster_subsamples": sub, "slope_log_se_on_log_effective_clusters": round(slope, 3), "planning": plan, "dilution": loss, "seconds": round(time.time() - t0)}  # fmt: skip
    Path("paper/analysis/pilot_extension.json").write_text(json.dumps(out, indent=1) + "\n")  # fmt: skip
    print(json.dumps(out, indent=1))


if __name__ == "__main__":
    main()
