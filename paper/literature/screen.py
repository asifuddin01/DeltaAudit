"""Rule-assisted title/abstract screening (paper/00_review_protocol.md). Writes screening.csv.

Usage: python screen.py <work dir with records.json and snow.json>. Every decision keeps its rule, so
it can be audited; `overrides.csv` (key, decision, reason) holds decisions made by reading.
"""

import csv
import json
import re
import sys
from collections import Counter
from pathlib import Path

HERE, WORK = Path(__file__).parent, Path(sys.argv[1])


def norm(t):
    return re.sub(r"[^a-z0-9]", "", (t or "").lower())[:90]


recs: dict[str, dict] = {}
for r in json.loads((WORK / "records.json").read_text()):
    recs[norm(r["title"])] = {**r, "source": "database"}
for r in json.loads((WORK / "snow.json").read_text()).values():
    if r["title"] and norm(r["title"]) not in recs:
        recs[norm(r["title"])] = {**r, "source": "snowball", "id": ""}
over = {}
if (HERE / "overrides.csv").exists():
    for o in csv.DictReader(open(HERE / "overrides.csv")):
        over[norm(o["title"])] = (o["decision"], o["reason"])


def S(p: str, x: str) -> bool:
    return re.search(p, x) is not None


def decide(r: dict) -> tuple[str, str]:
    ti, ab = (
        r["title"].lower(),
        re.sub(r"<[^>]+>", " ", r.get("abstract") or "").lower(),
    )
    x = ti + " " + ab
    if S(r"^(correction|erratum|retraction|author correction|review for|poster)", ti):
        return "exclude", "X0 correction, review report or poster"
    gen = S(
        r"genetic perturb|gene perturb|perturb-?seq|crispr|knock-?(down|out)|perturbation of (a )?gene|gene knock|genetic intervention|unseen gene|perturbed gene|transcription factor perturb",
        x,
    )
    expr = S(
        r"transcript|gene expression|single-cell|single cell|scrna|perturb-?seq|rna-seq",
        x,
    )
    pred = S(r"predict|in silico perturb|virtual cell|forecast|imput", x)
    evalw = S(
        r"benchmark|baseline|evaluat|metric|comparison of|systematic (variation|comparison)|calibrat|reproducib|mode collapse|fail|leakage",
        x,
    )
    bias = S(
        r"gene ontology|gene function|protein function|annotation|interactome|protein.protein interaction|protein interaction|gene network|biological network|knowledge graph",
        x,
    )
    biasw = S(
        r"\bbias|circular|leak|confound|multifunctional|node degree|degree (bias|distribution|prior)|temporal (hold|split)|time-?(split|delay|lapse)|hold-?out|guilt|shortcut|study bias|under-?stud|well-studied|evolution of (the )?(go|gene ontology)|evidence code",
        x,
    )
    if (
        bias
        and biasw
        and not (gen and pred)
        and S(
            r"function|annotation|interaction|gene ontology|network|knowledge graph", ti
        )
    ):
        return (
            "include",
            "I3 bias, circularity or temporal issues in annotation or network prediction",
        )
    if not (S(r"perturb", x) or gen):
        return "exclude", "X1 not about perturbation or annotation bias"
    if not expr:
        return "exclude", "X2 outcome is not transcriptional"
    if S(r"\b(drug|chemical|compound|small.molecule|chemo)", x) and not gen:
        return "exclude", "X3 chemical perturbation only"
    if not pred:
        return "exclude", "X4 no prediction of perturbation response"
    if S(r"review|perspective|roadmap|opinion|survey|challenges and", ti) and not S(
        r"benchmark", ti
    ):
        return (
            "background",
            "B1 review or perspective (read for context and references)",
        )
    unseen = S(
        r"unseen|held-?out|novel (gene|perturb|genetic|multigene)|unperturbed genes|generali[sz]|out-of-distribution|never (been )?(perturbed|observed)|extrapolat|zero-shot|unmeasured|untested",
        x,
    )
    if (
        S(r"perturb", x)
        and evalw
        and S(
            r"benchmark|baseline|metric|evaluat|reference|spurious|calibrat|systematic|comparison|control",
            ti,
        )
    ):
        return "include", "I2 benchmark, metric or evaluation study"
    if gen and unseen and S(r"perturb", x):
        return "include", "I1 predicts or evaluates unseen genetic perturbations"
    if gen and S(
        r"gene regulatory network|grn inference|network inference|causal discovery", x
    ):
        return "exclude", "X5 network inference, not response prediction"
    if gen and evalw:
        return (
            "unclear",
            "U1 genetic perturbation and evaluation, no unseen-perturbation wording",
        )
    return "exclude", "X6 perturbation modelling without unseen genetic perturbations"


def final(k: str, r: dict) -> tuple[str, str]:
    if k in over:
        return over[k]
    d, why = decide(r)
    ti = r["title"].lower()
    suggests = S(r"perturb", ti) and S(
        r"predict|response|model|benchmark|evaluat|virtual|learn|framework|generali|unseen|foundation|baseline|metric",
        ti,
    )
    if (
        d == "exclude"
        and why[:2] in ("X2", "X3", "X4", "X5", "X6")
        and suggests
        and not S(r"drug|chemical|compound|molecul(e|ar design)", ti)
    ):
        return (
            "unclear",
            f"U2 title suggests perturbation prediction (rule said {why[:2]})",
        )
    return d, why


rows = []
for k, r in recs.items():
    d, why = final(k, r)
    rows.append(
        [
            r["title"],
            r.get("year"),
            r.get("doi") or r.get("id", ""),
            r.get("venue", ""),
            r["source"],
            d,
            why,
            "read" if k in over else "rule",
        ]
    )
for t in (
    csv.DictReader(open(HERE / "targeted.csv"))
    if (HERE / "targeted.csv").exists()
    else []
):
    if norm(t["title"]) not in recs:
        rows.append(
            [
                t["title"],
                t["year"],
                t["doi_or_id"],
                "",
                "targeted",
                "include",
                "T1 " + t["why"],
                "read",
            ]
        )
rows.sort(key=lambda r: (r[5], r[6], str(r[1])))
with open(HERE / "screening.csv", "w", newline="") as f:
    w = csv.writer(f)
    w.writerow(
        ["title", "year", "doi_or_id", "venue", "source", "decision", "reason", "basis"]
    )
    w.writerows(rows)
print(len(rows), Counter(r[5] for r in rows))
for (d, why), n in sorted(Counter((r[5], r[6]) for r in rows).items()):
    print(f"{n:5d}  {d:10s} {why}")
