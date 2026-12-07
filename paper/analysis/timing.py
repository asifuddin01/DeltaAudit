"""E10 of pilot_amendment_6.md: time of the estimand code on synthetic data of the confirmatory screens'
sizes, and the projected hours of the primary analysis of one screen. No screen is read.
Run from the repo root: uv run python paper/analysis/timing.py
Writes paper/analysis/timing.json.
"""

import json
import os
import platform
import time
from pathlib import Path

import numpy as np
import provenance as pv
from graph_premise import MIN_J, TOP_K

OUT = Path("paper/analysis/timing.json")
GENES, MEASURED, TERMS, VOCAB, N_FOLDS = (1070, 2500, 5000), 8000, 20, 6000, 5

# The primary analysis of one screen (pilot_amendment_6.md, E10)
N_NULL, R, REPEATS, RQ1_REPEATS = 10, 20, 5, 20
CONTRASTS, PLACEBOS, PLACEBO_DRAWS, PLACEBO_NULL, RQ4_SIZES = 3, 20, 10, 3, 6


def counts() -> dict[str, int]:
    """Skill evaluations (five folds each) and similarity matrices of one screen's primary analysis."""
    skills = {
        "RQ1": RQ1_REPEATS * 2 * (1 + N_NULL),
        "matched contrasts": CONTRASTS * (1 + R) * REPEATS * (1 + N_NULL),
        "block placebos": CONTRASTS
        * PLACEBOS
        * (1 + PLACEBO_DRAWS)
        * (1 + PLACEBO_NULL),
        "RQ4 thinning": RQ4_SIZES * REPEATS * (1 + N_NULL),
    }
    sims = 1 + CONTRASTS * (1 + R) + CONTRASTS * PLACEBOS * (1 + PLACEBO_DRAWS) + RQ4_SIZES * REPEATS  # fmt: skip
    return skills | {"skills": sum(skills.values()), "similarities": sims}


def world(n: int, rng) -> tuple:
    """Synthetic annotation sets (terms drawn with Zipf-like frequencies), responses and folds."""
    p = 1.0 / np.arange(1, VOCAB + 1)
    p /= p.sum()
    sets = [
        {f"T{t}" for t in rng.choice(VOCAB, TERMS, replace=False, p=p)}
        for _ in range(n)
    ]
    y = rng.normal(size=(n, MEASURED))
    keep = np.ones((n, MEASURED), bool)
    keep[np.arange(n), np.arange(n) % MEASURED] = False  # the target gene is not scored
    folds = rng.permutation(np.arange(n) % N_FOLDS)
    return sets, y, keep, folds


def main() -> None:
    c, out = counts(), {"plan": "pilot_amendment_6.md", "per_size": {}}
    out["counts_per_screen"] = c
    out["machine"] = {"system": platform.system(), "machine": platform.machine(), "cpus": os.cpu_count(), "numpy": np.__version__}  # fmt: skip
    for n in GENES:
        sets, y, keep, folds = world(n, np.random.default_rng(n))
        t = time.perf_counter()
        s = pv.similarity(sets)
        t_sim = time.perf_counter() - t
        t = time.perf_counter()
        pv.skill(s, y, keep, folds, TOP_K, MIN_J)
        t_skill = time.perf_counter() - t
        hours = (c["skills"] * t_skill + c["similarities"] * t_sim) / 3600
        out["per_size"][str(n)] = {"seconds_similarity": round(t_sim, 3), "seconds_skill": round(t_skill, 3), "hours_per_screen": round(hours, 2)}  # fmt: skip
        print(n, out["per_size"][str(n)], flush=True)
    OUT.write_text(json.dumps(out, indent=1) + "\n")
    print(json.dumps(out["counts_per_screen"]))


if __name__ == "__main__":
    main()
