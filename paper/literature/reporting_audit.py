"""LR6: do papers that feed curated knowledge to a model say which release of it they used?

Frame: audit_frame.csv (all included I1, I2 and T1 records; full texts read from PMC XML or arXiv HTML on 2026-12-03).
Codes were assigned by reading passages found by pattern searches; definitions are in 00_review_protocol.md,
Amendment 1. Writes reporting_audit.csv (one row per openly readable full text) and reporting_audit.json (counts).
"""

import csv
import json
from collections import Counter
from pathlib import Path

HERE = Path(__file__).parent
FRAME = {int(r["frame_no"]): r for r in csv.DictReader(open(HERE / "audit_frame.csv"))}

# frame_no: (name, knowledge used as model input, code, what the paper states, stated release vs earliest screen, restricts, discusses)
E = {
    1: ("Manatee", "TRRUST", "undated", "cites the database", "", "", ""),
    5: ("GraphReach", "GO graph", "undated", "cites GO", "", "", ""),
    10: ("GRAPE", "text descriptions of genes, embedded", "undated", "no source date found", "", "", ""),
    18: ("EMBER", "STRING", "dated", "STRING v12", "later", "", "unevenly annotated prior; STRING and GO share literature; gains do not establish independence from prior-knowledge bias"),
    19: ("Scouter", "text embeddings", "inherited", "embeddings from the GenePT paper", "", "", ""),
    23: ("RELAY", "GO, Reactome, CORUM, STRING, BioPlex", "inherited", "graph from PerturbQA; a separate coverage analysis is dated (GO 2026-05-21, STRING 12.5)", "", "", ""),
    26: ("VCLMU", "GO, Hallmark, PROGENy, STRING, Reactome", "undated", "cites the databases", "", "", ""),
    32: ("AdaPert", "STRING; text descriptions", "partial", "STRING v11.5; text undated", "earlier", "", ""),
    33: ("ALIGNED", "OmniPath, GO", "inherited", "GO graph from GEARS; OmniPath cited", "", "", "outdated information and bias towards better-studied pathways"),
    36: ("PerturbDiff", "text embeddings", "partial", "summaries by gpt-5-mini, or GenePT", "later", "", ""),
    37: ("DRIFT", "STRING, Reactome", "inherited", "features from the scBIG implementation", "", "", ""),
    40: ("T-cell prediction challenge", "STRING, NCBI, GO among participants' features", "undated", "cites the databases", "", "", ""),
    45: ("AROMA", "STRING, CORUM, GO, Reactome", "undated", "cites the databases", "", "", ""),
    48: ("PertMind", "graph over seven databases", "undated", "cites the databases", "", "", "historical bias of the sources may privilege well-studied genes"),
    54: ("scLAMBDA", "text embeddings", "inherited", "GenePT", "", "", ""),
    55: ("biolord", "GO graph", "inherited", "GEARS graph", "", "", ""),
    57: ("BioDSNN", "GO graph, Reactome", "inherited", "GO handling from GEARS; Reactome via a package", "", "", ""),
    58: ("AttentionPert", "GO graph", "inherited", "constructed following GEARS", "", "", ""),
    59: ("GEARS", "GO graph", "undated", "cites GO", "", "", ""),
    63: ("GARM", "GO, text embeddings", "inherited", "file from the GEARS repository; GenePT record", "", "", ""),
    64: ("PerturbNet", "GO annotation vectors", "undated", "GO web address", "", "evidence codes (IEA, ND, NAS removed)", ""),
    70: ("TxPert (arXiv)", "STRING, GO, two screen-derived graphs", "undated", "cites the databases", "", "", "prior information known to be incomplete and biased to some degree"),
    73: ("histogram model", "text embeddings", "inherited", "as in GenePT", "", "", ""),
    75: ("MORPH", "text embeddings; DepMap screens", "inherited", "GenePT; number of DepMap lines", "", "", ""),
    85: ("PertAdapt", "GO similarity mask", "undated", "cites GO", "", "", ""),
    93: ("pertTF", "GO graph fitted with a K562 screen", "inherited", "as in GEARS", "", "", ""),
    122: ("MultiPert", "GO graph embeddings", "inherited", "pre-trained embeddings from GEARS", "", "", ""),
    131: ("Stable-Shift", "STRING, GO", "undated", "cites the databases", "", "", "priors assumed available before the experiment; annotation bias named as a limitation"),
    132: ("MechPert", "protein-interaction network (some variants); language-model regulators", "undated", "no source date found", "", "", "publication and annotation bias in less studied lineages; the evaluation screen is likely in the language model's training data"),
    137: ("scBIG", "STRING", "undated", "cites the database", "", "", ""),
    138: ("Do perturbation predictors learn gene interactions?", "GO graph of GEARS (ablated)", "inherited", "GEARS", "", "", ""),
    139: ("S1Pert", "curated functional annotation as text", "undated", "no source date found", "", "", ""),
    140: ("scBIG++", "STRING", "inherited", "scaffold from scBIG", "", "", ""),
    143: ("The Delta Gap", "GO in three ways", "inherited", "GEARS", "", "", ""),
    144: ("Fawkes et al.", "STRING, GO, two screen-derived graphs", "inherited", "graphs from TxPert", "", "", ""),
    158: ("OCCAM", "GO and STRING neighbourhoods, text embeddings", "undated", "cites the databases; GenePT", "", "", ""),
    175: ("scYeast", "GO graph", "undated", "cites GO", "", "", ""),
    195: ("CORE", "merged biomedical graphs", "inherited", "assembled from published graphs", "", "", ""),
    204: ("Csendes et al.", "GO vectors", "undated", "downloaded through a Python package", "", "", ""),
    215: ("Ahlmann-Eltze et al.", "GO embedding", "inherited", "GEARS annotations", "", "", ""),
    219: ("Kernfeld et al.", "many regulatory networks", "undated", "points to repository metadata (not searched)", "", "", ""),
    248: ("GeneGeoFlow", "GO graph", "dated", "GO release of 2026-03-01", "later", "", ""),
    249: ("Panagopoulos et al.", "GO vectors, GEARS graph", "inherited", "features as in Csendes et al.; GEARS", "", "", ""),
}  # fmt: skip
# reports accuracy or gain as a function of how much is known about the perturbed gene
STRATIFIES = {
    18: "STRING degree", 45: "PubMed popularity, graph degree", 59: "connectivity in the GO graph", 70: "Pharos knowledge level, graph degree",
    131: "sparse graph neighbourhoods", 144: "number of graph neighbours",
}  # fmt: skip
NOT = {
    7: "database used only to interpret results", 12: "chemical perturbation", 22: "chemical perturbation", 29: "source of the regulatory graph not named",
    42: "outcome is not transcriptional", 66: "database used only to evaluate", 103: "database used only to evaluate", 142: "GO used only to measure distance from training",
    159: "outcome is not a response to an unseen perturbation",
}  # fmt: skip


def main() -> None:
    rows = []
    for i, r in FRAME.items():
        if not r["full_text_source"]:
            continue
        name, know, code, states, rel, restr, disc = E.get(
            i, ("", "", "", "", "", "", "")
        )
        rows.append({**r, "eligible": "yes" if i in E else "no", "reason_if_not": "" if i in E else NOT.get(i, "no knowledge supplied to, or studied in, a model of the paper was found"),
                     "name": name, "knowledge_input": know, "code": code, "states": states, "release_vs_earliest_screen": rel, "restricts": restr, "discusses": disc, "stratifies": STRATIFIES.get(i, "")})  # fmt: skip
    assert all(
        FRAME[i]["full_text_source"] for i in E
    ), "coded a paper without a full text"
    with open(HERE / "reporting_audit.csv", "w", newline="") as f:
        w = csv.DictWriter(f, rows[0])
        w.writeheader()
        w.writerows(rows)
    n = Counter(e[2] for e in E.values())
    rel = Counter(e[4] for e in E.values() if e[4])
    out = {
        "frame": len(FRAME), "open": len(rows), "eligible": len(E), "dated": n["dated"], "partial": n["partial"], "inherited": n["inherited"], "undated": n["undated"],
        "any_date": n["dated"] + n["partial"], "no_date": n["inherited"] + n["undated"], "share_no_date": (n["inherited"] + n["undated"]) / len(E),
        "later": rel["later"], "earlier": rel["earlier"], "restricts_evidence": sum(bool(e[5]) for e in E.values()), "restricts_date": 0,
        "discusses": sum(bool(e[6]) for e in E.values()), "stratifies": len(STRATIFIES), "stratifies_or_discusses": len({i for i, e in E.items() if e[6]} | set(STRATIFIES)), "from_gears": sum("GEARS" in e[3] and e[2] == "inherited" for e in E.values()), "from_genept": sum("GenePT" in e[3] and e[2] == "inherited" for e in E.values()),
        "open_pmc": sum(r["full_text_source"].startswith("PMC") for r in rows), "open_arxiv": sum(r["full_text_source"].startswith("arXiv") for r in rows),
    }  # fmt: skip
    assert out["any_date"] + out["no_date"] == out["eligible"]
    (HERE / "reporting_audit.json").write_text(json.dumps(out, indent=1) + "\n")
    print(json.dumps(out))


main()
