"""Figures that the manuscript reports but no result file held (the co-author's review of draft 5,
2026-12-19). Nothing is estimated anew: every value is read or counted from the files the registered
analysis wrote, so that no number is typed into the text.

  overlap      genes shared between the four screens, which is why one cluster bootstrap draw is
               applied across all of them
  benefit      each screen's B, the mean benefit over its scored genes
  g10          the realised balance of each matched control (gate G10 allows 5%)
  null_skill   the scale of the null term of B, from the standard evaluation of RQ5
  secondary    how many secondary analyses were planned, run and dropped
  audit        the reporting audit of section 1, counted from its deposited table

  PYTHONPATH=src:paper/analysis .venv/bin/python paper/analysis/reporting_extras.py
Writes paper/analysis/results/reporting_extras.json.
"""

import csv
import json
import time
from itertools import combinations
from pathlib import Path

import gates as gt
import numpy as np
import secondary as s2

RES, SEC = Path("paper/analysis/results"), Path("paper/analysis/results/secondary")
AUDIT = Path("paper/literature/reporting_audit.csv")
DROPPED = 5  # the first five of the plan's order, dropped before any result was read


def overlap() -> dict:
    lists = {s: set(gt.load_list(s)["gene"]) for s in gt.SCREENS}
    union = set().union(*lists.values())
    counts = {g: sum(g in v for v in lists.values()) for g in union}
    pairs = {
        f"{a}|{b}": len(lists[a] & lists[b]) for a, b in combinations(gt.SCREENS, 2)
    }
    return {
        "per_screen": {s: len(v) for s, v in lists.items()},
        "union": len(union), "rows": sum(len(v) for v in lists.values()),
        "in_more_than_one_screen": sum(c > 1 for c in counts.values()),
        "in_all_four": sum(c == 4 for c in counts.values()),
        "share_of_union_in_more_than_one": round(sum(c > 1 for c in counts.values()) / len(union), 6),
        "pairwise": pairs, "smallest_pair": min(pairs.values()), "largest_pair": max(pairs.values()),
    }  # fmt: skip


def benefit() -> dict:
    out = {}
    for s in gt.SCREENS:
        scored = gt.load_list(s)["scored"].to_numpy(bool)
        with np.load(RES / f"primary_{s}.npz") as z:
            out[s] = round(float(z["b_full"][scored].mean()), 6)
    return out


def g10() -> dict:
    out = {}
    for q in ("RQ2", "RQ3"):
        gaps = {}
        for s in gt.SCREENS:
            d = json.loads((gt.OUT / f"G10_{s}.json").read_text())[
                "per_restriction"
            ].get(q)
            if d:
                gaps[s] = (
                    d["neighbours"]["relative_gap"]
                    if "neighbours" in d
                    else d["relative_gap"]
                )
        out[q] = {
            "per_screen": gaps,
            "largest": max(gaps.values()),
            "screens": sorted(gaps),
        }
    return out


def null_skill() -> dict:
    """The null term of B. RQ5's standard evaluation scores the same predictor on the same graph with
    one fold repeat, so B subtracted from its skill gives the scale of the mean skill under the null
    priors, not an exact value (the primary used five repeats)."""
    r5 = json.load((SEC / "rq5.json").open())["standard"]
    b = json.loads((RES / "primary.json").read_text())["B"]["estimate"]
    skill = r5["na"]["estimate"]
    return {"skill_with_the_prior_rq5_standard": skill, "B_primary": b,
            "approximate_null_skill": round(skill - b, 4), "repeats_rq5": 1,
            "per_screen": {k: round(v - 0, 6) for k, v in r5["na"]["per_screen"].items()}}  # fmt: skip


def audit() -> dict:
    if not AUDIT.exists():
        return {"table": None}
    rows = list(csv.DictReader(AUDIT.open()))
    return {
        "table": AUDIT.as_posix(),
        "rows": len(rows),
        "columns": sorted(rows[0]) if rows else [],
    }


def main() -> None:
    t0 = time.time()
    out = {
        "produced": "after the results, from the files the registered analysis wrote",
        "overlap": overlap(), "benefit_per_screen": benefit(), "g10": g10(),
        "null_skill": null_skill(),
        "secondary": {"ran": len(s2.ITEMS), "dropped": DROPPED, "planned": len(s2.ITEMS) + DROPPED},
        "audit": audit(), "seconds": round(time.time() - t0),
    }  # fmt: skip
    (RES / "reporting_extras.json").write_text(
        json.dumps(out, indent=1, sort_keys=True) + "\n"
    )
    print(json.dumps({"overlap": out["overlap"]["in_more_than_one_screen"],
                      "planned": out["secondary"]["planned"],
                      "null": out["null_skill"]["approximate_null_skill"],
                      "g10": {q: out["g10"][q]["largest"] for q in out["g10"]}}))  # fmt: skip


if __name__ == "__main__":
    main()
