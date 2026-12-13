"""Every number that a figure prints, read from the registered settings, the gate files and the result
files, never typed (CLAUDE.md, hard rule 4)."""

import json
import re
import subprocess
from pathlib import Path

import confirmatory as cf
import gates as gt
import graph_premise as gp

RESULTS = cf.OUT
SECONDARY = RESULTS / "secondary"
GATES = gt.OUT
SCREENS = gt.SCREENS
LABEL = {
    "rpe1": "RPE1",
    "k562_gw": "K562 genome-wide",
    "hepg2": "HepG2",
    "jurkat": "Jurkat",
}
SHORT = {"rpe1": "RPE1", "k562_gw": "K562", "hepg2": "HepG2", "jurkat": "Jurkat"}
STUDY = {"replogle": "Replogle 2022", "nadig": "Nadig 2025"}


def _json(path: Path) -> dict:
    return json.loads(Path(path).read_text())


def _date(path) -> str:
    return re.search(r"(\d{4}-\d{2}-\d{2})", str(path)).group(1)


def thousands(n: int) -> str:
    return f"{n:,}"


def short_k(n: float) -> str:
    return f"{n / 1000:.1f}k"


def screens() -> list[dict]:
    """Per confirmatory screen: knockdowns, scored knockdowns, measured genes, study, pre-screen
    release. Measured genes: the genes of the screen's file (recorded by the smoke run, which reads
    only their names) less those dropped as not finite (gate G4)."""
    smoke, g4 = _json(RESULTS / "smoke.json"), _json(GATES / "G4.json")["per_screen"]
    out = []
    for s in SCREENS:
        g9, g2 = _json(GATES / f"G9_{s}.json"), _json(GATES / f"G2_{s}.json")
        out.append({"id": s, "label": LABEL[s], "short": SHORT[s], "genes": g9["genes"], "scored": g9["scored"],
                    "measured": smoke[s]["measured"] - g4[s]["measured_genes_dropped"],
                    "group": gt.GROUP[s], "study": STUDY[gt.GROUP[s]], "pre_release": _date(g2["pre_screen_release"]),
                    "public": g2["dates"]["public_date"], "coverage": g2["coverage"],
                    "median_cells": g9["median_cells"]})  # fmt: skip
    return out


def settings() -> dict:
    """The registered settings of the analysis, from the code that ran it."""
    import provenance as pv

    return {"k": gp.TOP_K, "tau": gp.MIN_J, "cut": gp.CUT, "folds": cf.N_FOLDS, "nulls": cf.N_NULL,
            "repeats_rq1": cf.REPEATS_RQ1, "repeats": cf.REPEATS, "matched": cf.N_MATCHED,
            "placebos": cf.N_PLACEBOS, "boot": cf.B, "level": pv.FAMILY_LEVEL, "delta": cf.DELTA,
            "phenotype": sorted(gp.PHENOTYPE, key=["IMP", "IGI", "HMP", "HGI"].index),
            "registered": _date(gp.GAF), "base": _date(gt.BASE),
            "pre": {g: _date(p) for g, p in gt.PRE.items()}}  # fmt: skip


def gates() -> dict:
    g3, g4, prim = (
        _json(GATES / "G3.json"),
        _json(GATES / "G4.json"),
        _json(RESULTS / "primary.json"),
    )
    return {"family": prim["family"], "rq2_power": g3["RQ2"]["power"], "rq2_g8": g3["RQ2"]["g8"],
            "rq3_g8": g3["RQ3"]["g8"], "g4_d": g4["d"], "g4_passes": g4["passes"]}  # fmt: skip


def registration() -> dict:
    """Dates of the two registration steps: the commit dates of their release tags."""

    def day(tag):
        iso = subprocess.run(["git", "log", "-1", "--format=%cI", tag], capture_output=True, text=True, check=True).stdout  # fmt: skip
        return iso.strip()[:10]

    return {
        "step1": day("v1.2.0"),
        "step2": day("v1.2.1"),
        "step1_tag": "v1.2.0",
        "step2_tag": "v1.2.1",
    }


def primary() -> dict:
    return _json(RESULTS / "primary.json")


def secondary(item: str) -> dict:
    return _json(SECONDARY / f"{item}.json")


def short(n: int) -> str:
    """A count with a thousands separator below 100,000 (10,000 draws), as the methods write it."""
    return f"{n:,}"


def restrictions() -> dict:
    """Per screen, the size of the registered RQ2 and RQ3 restrictions and the balance of their
    controls (gate G10), from the graphs and gene lists alone."""
    out = {}
    for s in SCREENS:
        g10 = _json(GATES / f"G10_{s}.json")
        pr = g10["per_restriction"]
        out[s] = {"genes": g10["genes"],
                  "rq2_pairs": pr["RQ2"]["pairs_removed"], "rq2_genes": pr["RQ2"]["genes_losing_a_term"],
                  "rq2_neighbour_gap": pr["RQ2"]["neighbours"]["relative_gap"], "rq2_amount_gap": pr["RQ2"]["amount"]["relative_gap"],
                  "rq3_pairs": pr["RQ3"]["pairs_removed"], "rq3_genes": pr["RQ3"]["genes_losing_a_term"],
                  "rq3_neighbour_gap": pr["RQ3"]["relative_gap"]}  # fmt: skip
    return out


def public_dates() -> dict:
    """Per date group: the public date of its screens and what made them public (section 3.3)."""
    d = _json(Path("paper/analysis/dates.json"))["screens"]
    out = {}
    for g in ("replogle", "nadig"):
        pre, rel = d[g]["first_public"], (d[g].get("data_release") or {}).get("date")
        public = min(x for x in (pre, rel) if x)
        out[g] = {
            "public": public,
            "by": "preprint" if public == pre else "data release",
            "preprint": pre,
            "data_release": rel,
        }
    return out


def discovery() -> dict:
    """The discovery screen and what was fixed on it before step 1."""
    pilot = _json(Path("paper/analysis/pilot.json"))
    amend = sorted(Path("paper/analysis").glob("pilot_amendment_*.md"))
    controls = sorted(
        p.stem for p in Path("paper/analysis/controls").glob("PC[0-9].json")
    )
    return {
        "genes": pilot["n_genes"],
        "clusters": pilot["n_clusters"],
        "amendments": len(amend),
        "controls": controls,
    }


def gate_report() -> dict:
    """The outcome of every gate between the two registration steps, from the gate files. Reliability is
    G7's: the split-half correlation (Spearman-Brown) where single cells exist (HepG2, Jurkat), the
    pseudobulk estimate elsewhere (section 3.11)."""
    g3, g4, g7 = (
        _json(GATES / "G3.json"),
        _json(GATES / "G4.json"),
        _json(GATES / "G7.json"),
    )
    g2 = {s: _json(GATES / f"G2_{s}.json") for s in SCREENS}
    g9 = {s: _json(GATES / f"G9_{s}.json") for s in SCREENS}
    r0 = {s: _json(GATES / f"r0_{s}.json")["r0"] for s in SCREENS}
    rs = restrictions()
    margin = g3["margin"]
    copied3 = g3["RQ3"]["pc8_pooled"]["copied:3"]
    return {"genes": {s: g9[s]["genes"] for s in SCREENS},
            "coverage_min": min(g2[s]["coverage"] for s in SCREENS), "dates_match": all(g2[s]["dates"]["matches"] for s in SCREENS),
            "rq2_gap_max": max(abs(rs[s]["rq2_neighbour_gap"]) for s in SCREENS), "rq3_gap_max": max(abs(rs[s]["rq3_neighbour_gap"]) for s in SCREENS),
            "rq2_power": g3["RQ2"]["power"], "rq2_in": g3["RQ2"]["in_family"], "rq3_g8": g3["RQ3"]["g8"], "rq3_in": g3["RQ3"]["in_family"],
            "rq3_pc8_share": abs(copied3["mean_planted"]) / margin, "rq3_pc8_inside": copied3["inside_share"],
            "g4_d": g4["d"], "g4_passes": g4["passes"],
            "reliability_medians": {s: g7[s].get("split_half", g7[s]["reliability_from_pseudobulk"])[1] for s in SCREENS}, "r0": r0}  # fmt: skip


def secondary_status() -> dict:
    """The secondary items: how many were planned, written and cut."""
    import secondary as s2

    done = {i: secondary(i) for i in s2.ITEMS if (SECONDARY / f"{i}.json").exists()}
    return {
        "items": len(s2.ITEMS),
        "written": len(done),
        "cut": sum(bool(d.get("cut")) for d in done.values()),
    }


def milestones() -> dict:
    """Dates of the steps after registration, from the repository and the run logs."""

    def added(path):
        iso = subprocess.run(["git", "log", "--diff-filter=A", "--format=%cI", "--", path], capture_output=True, text=True, check=True).stdout  # fmt: skip
        return iso.strip().splitlines()[-1][:10]

    log = (
        (RESULTS / "logs" / "primary.log").read_text().strip().splitlines()[-1]
    )  # "# exit 0 | YYYY-MM-DD HH:MM:SS +0600"
    return {"primary_ended": re.search(r"(\d{4}-\d{2}-\d{2})", log).group(1), "primary_exit": log.split("|")[0].strip("# ").strip(),
            "secondary_committed": added("paper/analysis/secondary_plan.md")}  # fmt: skip


DOI = {
    "v1.2.0": "10.5281/zenodo.24967590",
    "v1.2.1": "10.5281/zenodo.24993082",
}  # Zenodo records of the two steps


def per_gene(screen: str, item: str = "primary") -> dict:
    """Per-gene arrays of the primary run, or of a secondary item, with the scored mask of the gene
    list (gate G9)."""
    import numpy as np
    import pandas as pd

    path = (
        RESULTS / f"primary_{screen}.npz"
        if item == "primary"
        else SECONDARY / f"{item}_{screen}.npz"
    )
    with np.load(path) as z:
        out = {k: z[k] for k in z.files}
    out["scored"] = pd.read_csv(GATES / f"G9_{screen}.tsv", sep="\t")[
        "scored"
    ].to_numpy(bool)
    return out


MARKERS = {
    "rpe1": "o",
    "k562_gw": "s",
    "hepg2": "^",
    "jurkat": "D",
}  # one marker shape per screen, in every figure
