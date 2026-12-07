"""Level of the score under random folds on the discovery screen: skill with the prior and with its null.

The level is the only outcome quantity the pilot plan lets out (it is already public). No contrast is computed.
Run from the repo root: uv run python paper/analysis/levels.py
Writes paper/analysis/levels.json.
"""

import json
from pathlib import Path

import numpy as np
import provenance as pv
from graph_premise import MIN_J, TOP_K
from pilot import DS, N_FOLDS, N_NULL, REPEATS, SEED, load


def main() -> None:
    w = load(DS)
    y, keep, labels, full = w["y"], w["keep"], w["labels"], w["full"]
    counts = np.array([len(x) for x in full])
    strata = np.searchsorted(np.quantile(counts, [0.2, 0.4, 0.6, 0.8]), counts)
    perms = [pv.permute_within(strata, np.random.default_rng([SEED, i])) for i in range(N_NULL)]  # fmt: skip
    s, skills, nulls, no_neighbour = pv.similarity(full), [], [], []
    for r in range(REPEATS):
        rng = np.random.default_rng([SEED, 100 + r])
        cd = pv.cluster_folds(labels, N_FOLDS, rng)
        folds = pv.random_folds(np.bincount(cd), rng)
        skills.append(pv.skill(s, y, keep, folds, TOP_K, MIN_J))
        nulls.append(np.mean([pv.skill(s[np.ix_(p, p)], y, keep, folds, TOP_K, MIN_J) for p in perms], axis=0))  # fmt: skip
        no_neighbour.append(np.mean([(s[np.ix_(np.flatnonzero(folds == f), np.flatnonzero(folds != f))].max(axis=1) < MIN_J).sum() for f in range(N_FOLDS)]) * N_FOLDS / len(y))  # fmt: skip
    skill, null = float(np.mean(skills)), float(np.mean(nulls))
    out = {"screen": DS, "n_genes": len(y), "skill": round(skill, 4), "null_skill": round(null, 4), "benefit": round(skill - null, 4),
           "share_without_a_neighbour": round(float(np.mean(no_neighbour)), 4)}  # fmt: skip
    # sanity: the pilot's level must be reproduced exactly
    pilot = json.loads(Path("paper/analysis/pilot.json").read_text())["random_split"]["benefit"]  # fmt: skip
    assert abs(out["benefit"] - pilot) < 1e-3, (out["benefit"], pilot)
    Path("paper/analysis/levels.json").write_text(json.dumps(out, indent=1) + "\n")
    print(json.dumps(out, indent=1))


if __name__ == "__main__":
    main()
