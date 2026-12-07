"""The sparse neighbour average (section 3.15; outside review, 2026-12-06): does it give the dense
version's predictions on the discovery screen, and how long does the primary analysis of one screen take
with it? The discovery screen's responses are public since v1.1.0; no confirmatory screen is read.

Run from the repo root: uv run python paper/analysis/sparse_check.py
Writes paper/analysis/sparse_check.json.
"""

import json
import os
import platform
import time
from pathlib import Path

import numpy as np
import provenance as pv
from graph_premise import MIN_J, TOP_K
from pilot import DS, N_FOLDS, SEED, load
from timing import GENES, counts, world

OUT = Path("paper/analysis/sparse_check.json")


def discovery() -> dict:
    """Largest differences between the two versions' predictions and skills, on random and cluster folds."""
    w = load(DS)
    y, keep, s = w["y"], w["keep"], pv.similarity(w["full"])
    rng = np.random.default_rng([SEED, 31])
    designs = {
        "random": rng.permutation(np.arange(len(y)) % N_FOLDS),
        "cluster": pv.shuffled_cluster_folds(w["labels"], N_FOLDS, rng),
    }
    out, tie = {"n_genes": len(y), "n_measured": y.shape[1]}, pv._tie_breaker(s.shape)
    for name, folds in designs.items():
        diff = 0.0
        for f in range(N_FOLDS):
            test, train = np.flatnonzero(folds == f), np.flatnonzero(folds != f)
            a = pv.neighbour_average(s, y, test, train, TOP_K, MIN_J, tie)
            b = pv.neighbour_average_dense(s, y, test, train, TOP_K, MIN_J, tie)
            diff = max(diff, float(np.abs(a - b).max()))
        t = time.perf_counter()
        sk = pv.skill(s, y, keep, folds, TOP_K, MIN_J)
        t_sparse = time.perf_counter() - t
        t = time.perf_counter()
        sk_dense = pv.skill(s, y, keep, folds, TOP_K, MIN_J, dense=True)
        t_dense = time.perf_counter() - t
        out[name] = {
            "max_abs_prediction_difference": diff,
            "max_abs_skill_difference": float(np.abs(sk - sk_dense).max()),
            "seconds_skill_sparse": round(t_sparse, 3), "seconds_skill_dense": round(t_dense, 3),
        }  # fmt: skip
        print(name, out[name], flush=True)
    return out


def timing() -> dict:
    """The synthetic worlds of timing.py, with both versions."""
    c, out = counts(), {}
    for n in GENES:
        sets, y, keep, folds = world(n, np.random.default_rng(n))
        t = time.perf_counter()
        s = pv.similarity(sets)
        t_sim = time.perf_counter() - t
        row = {"seconds_similarity": round(t_sim, 3)}
        for name, dense in (("sparse", False), ("dense", True)):
            t = time.perf_counter()
            pv.skill(s, y, keep, folds, TOP_K, MIN_J, dense=dense)
            t_skill = time.perf_counter() - t
            hours = (c["skills"] * t_skill + c["similarities"] * t_sim) / 3600
            row |= {f"seconds_skill_{name}": round(t_skill, 3), f"hours_per_screen_{name}": round(hours, 2)}  # fmt: skip
        out[str(n)] = row
        print(n, row, flush=True)
    return out


def main() -> None:
    out = {"counts_per_screen": counts(), "discovery": discovery()}
    out["per_size"] = timing()
    out["machine"] = {"system": platform.system(), "machine": platform.machine(), "cpus": os.cpu_count(), "numpy": np.__version__}  # fmt: skip
    OUT.write_text(json.dumps(out, indent=1) + "\n")


if __name__ == "__main__":
    main()
