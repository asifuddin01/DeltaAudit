"""E9 of pilot_amendment_6.md: how much of a gene's own knowledge the matched control removes, in the
cells of PC6 and in the real restrictions of the discovery screen.

Graph only. The planting is PC6's (partners are the most response-similar discovery genes, with PC6's
seeds); no benefit, skill or contrast is computed. Output: shares and counts.
Run from the repo root: uv run python paper/analysis/pc6_diagnostic.py
Writes paper/analysis/pc6_diagnostic.json.
"""

import json
import time
from pathlib import Path

import numpy as np
import provenance as pv
from graph_premise import PHENOTYPE, PREPRINT
from pilot import DS, SEED, load
from positive_controls import planted, response_similar

OUT = Path("paper/analysis/pc6_diagnostic.json")
N_REPS = 20  # as PC6


def shares(own, lost, pool) -> dict:
    """Among the genes that lose a term: how many terms they lose, the share whose control runs out of
    other terms (it then removes all of them), and the mean share of their own (kept) terms that the
    control removes. own: terms the restriction keeps; pool: kept terms the control may remove.
    """
    own, lost, pool = (np.asarray(x, dtype=float) for x in (own, lost, pool))
    hit = lost > 0
    removed = np.minimum(lost, pool)
    has_own = hit & (own > 0)
    return {
        "share_of_genes": float(hit.mean()),
        "mean_terms_lost": float(lost[hit].mean()),
        "share_running_out": float((lost[hit] > pool[hit]).mean()),
        "share_without_own_terms": float((own[hit] == 0).mean()),
        "mean_share_of_own_terms_removed": float(
            (removed[has_own] / own[has_own]).mean()
        ),
    }


def size(sets) -> np.ndarray:
    return np.array([len(s) for s in sets])


def main() -> None:
    t0, w = time.time(), load(DS)
    cut = PREPRINT[DS][1]
    base = pv.sets_where(w["ann"], lambda r: r[1] is None or r[1] < cut)
    similar = response_similar(w["y"])
    out = {
        "plan": "pilot_amendment_6.md",
        "screen": DS,
        "n_reps": N_REPS,
        "cells": {},
        "real": {},
    }
    for frac in (0.05, 0.2, 0.4):
        for m in (1, 3, 10):
            rows = []
            for rep in range(N_REPS):
                late = planted(base, similar, frac, m, np.random.default_rng([SEED, 5000 + rep]))  # fmt: skip
                own = size(base)
                rows.append(shares(own, size(late) - own, own))
            out["cells"][f"{frac}x{m}"] = {"fraction": frac, "terms": m} | {
                k: round(float(np.mean([r[k] for r in rows])), 4) for k in rows[0]
            }
    full = w["full"]
    has_pmid = pv.sets_where(w["ann"], lambda r: r[1] is not None)
    kept = {
        "RQ2": (base, [k & e for k, e in zip(base, has_pmid, strict=True)]),
        "RQ3": (pv.sets_where(w["ann"], lambda r: r[0] not in PHENOTYPE),) * 2,
    }
    for q, (k, pool) in kept.items():
        out["real"][q] = {
            key: round(v, 4)
            for key, v in shares(size(k), size(full) - size(k), size(pool)).items()
        }
    out["seconds"] = round(time.time() - t0)
    OUT.write_text(json.dumps(out, indent=1) + "\n")
    print(json.dumps(out, indent=1))


if __name__ == "__main__":
    main()
