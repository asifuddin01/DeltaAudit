"""Standard errors of RQ2 (second dating) and RQ3 with the corrected controls: the one of
pilot_amendment_3.md (I, E5) or the one of pilot_amendment_4.md (F, E8).

Blinded like pilot.py: the contrasts stay in memory and only standard errors and counts leave.
Run from the repo root: uv run python paper/analysis/matched_control.py [I|F]
Writes paper/analysis/matched_control.json (I) or matched_control_F.json (F).
"""

import json
import sys
import time
from pathlib import Path

import numpy as np
import provenance as pv
from graph_premise import MIN_J, PHENOTYPE, PREPRINT, TOP_K
from pilot import DS, N_DRAWS, N_FOLDS, N_NULL, REPEATS, SEED, load, se
from positive_controls import control_graph


def overlap(full, kept, eligible) -> dict:
    """How much of a control that draws from all (eligible) terms would hit the restricted ones."""
    lost = np.array([len(a) - len(b) for a, b in zip(full, kept, strict=True)])
    pool = full if eligible is None else [a & e for a, e in zip(full, eligible, strict=True)]  # fmt: skip
    restricted = [a - b for a, b in zip(full, kept, strict=True)]
    share = np.array([len(r & p) / max(len(p), 1) for r, p in zip(restricted, pool, strict=True)])  # fmt: skip
    others = [p - r for p, r in zip(pool, restricted, strict=True)]
    affected = lost > 0
    return {
        "affected_genes": int(affected.sum()),
        "restricted_share_of_pool": round(float(share[affected].mean()), 3),
        "shrinkage_lost_weighted": round(float(np.average(share[affected], weights=lost[affected])), 3),
        "genes_with_fewer_other_terms_than_lost": int(sum(len(o) < k for o, k in zip(others, lost, strict=True) if k > 0)),
    }  # fmt: skip


def main(kind: str = "I") -> None:
    t0, w = time.time(), load(DS)
    y, keep, labels, full, ann = w["y"], w["keep"], w["labels"], w["full"], w["ann"]
    counts = np.array([len(s) for s in full])
    strata = np.searchsorted(np.quantile(counts, [0.2, 0.4, 0.6, 0.8]), counts)
    perms = [pv.permute_within(strata, np.random.default_rng([SEED, i])) for i in range(N_NULL)]  # fmt: skip
    folds = []
    for r in range(REPEATS):
        rng = np.random.default_rng([SEED, 100 + r])
        cd = pv.cluster_folds(labels, N_FOLDS, rng)
        folds.append(pv.random_folds(np.bincount(cd), rng))

    def benefit(sets, fold):
        return pv.benefit(pv.similarity(sets), y, keep, fold, perms, TOP_K, MIN_J)

    def contrast_se(kept, eligible) -> float:
        diffs = []
        for r, f in enumerate(folds):
            rng = np.random.default_rng([SEED, 200 + r])
            restricted = benefit(kept, f)
            control = [benefit(control_graph(kind, full, kept, rng, eligible), f) for _ in range(N_DRAWS)]  # fmt: skip
            diffs.append(restricted - np.mean(control, axis=0))
        return se(np.mean(diffs, axis=0), labels)

    dated = pv.sets_where(ann, lambda r: r[1] is None or r[1] < PREPRINT[DS][1])
    has_pmid = pv.sets_where(ann, lambda r: r[1] is not None)
    no_pheno = pv.sets_where(ann, lambda r: r[0] not in PHENOTYPE)
    cases = {"RQ2": (dated, has_pmid), "RQ3": (no_pheno, None)}
    pilot = json.loads(Path("paper/analysis/pilot.json").read_text())
    margin = pilot["margins"]["5pct"]
    plan = {"I": "pilot_amendment_3.md", "F": "pilot_amendment_4.md"}[kind]
    out = {"plan": plan, "screen": DS, "se": {}, "se_piloted_control": {q: pilot["se"][q] for q in cases}, "overlap_of_piloted_control": {}, "margin_in_ses": {}}  # fmt: skip
    for q, (kept, eligible) in cases.items():
        out["se"][q] = round(contrast_se(kept, eligible), 5)
        out["overlap_of_piloted_control"][q] = overlap(full, kept, eligible)
        out["margin_in_ses"][q] = round(margin / out["se"][q], 1)
        print(q, "done", f"{time.time() - t0:.0f} s", flush=True)
    out["seconds"] = round(time.time() - t0)
    name = "matched_control.json" if kind == "I" else f"matched_control_{kind}.json"
    Path("paper/analysis", name).write_text(json.dumps(out, indent=1) + "\n")
    print(json.dumps(out, indent=1))


if __name__ == "__main__":
    main(*sys.argv[1:])
