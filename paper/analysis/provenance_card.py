"""The provenance card of the study (methodology, section 3.12; Supplementary Data 1).

A registered reporting item, produced after the results (docs/DECISIONS.md, 2026-12-18). It estimates
nothing anew: for each confirmatory screen it gathers what the analysis used and wrote, and checks the
gathered counts against the gate and result files.
  prior      the GO releases (file, SHA-256, dates in the file's header) and the screen's public date
  evidence   annotation rows of the screen's genes by evidence code in the registered release, and the
             pairs supported only by the codes that RQ3 removes
  coverage   genes with a GO term; terms per gene
  closeness  the largest similarity of a gene to a training gene (quartiles; shares above the levels of
             section 3.12) and the genes with a relative in the screen (GO cluster; CORUM unit)
  timing     late pairs (RQ2), the papers behind them, the second dating and the screens' own papers
  nulls, splits, code and results
and a table with one row per gene of each screen.

  PYTHONPATH=src:paper/analysis .venv/bin/python paper/analysis/provenance_card.py
Writes paper/analysis/results/provenance_card.json and provenance_card_genes.tsv.
"""

import csv
import gzip
import hashlib
import json
import re
import time
from collections import Counter
from pathlib import Path

import confirmatory as cf
import gates as gt
import numpy as np
import provenance as pv
import secondary as s2
from graph_premise import GAF, PHENOTYPE

RES, SEC, GATES = cf.OUT, cf.OUT / "secondary", gt.OUT
LEVELS = (
    0.3,
    0.5,
)  # section 3.12: shares of genes whose closest training gene is above these
COLUMNS = ("screen", "gene", "scored", "go_terms", "late_pair_lost_rq2", "phenotype_only_pair_lost_rq3",
           "no_early_pair", "closeness", "go_cluster", "go_cluster_relatives", "corum_unit_relatives",
           "reliability", "benefit", "benefit_random_folds", "benefit_cluster_disjoint")  # fmt: skip


def quartiles(a) -> list[float]:
    return [round(float(np.quantile(a, q)), 6) for q in (0.25, 0.5, 0.75)]


def sha_table(path: Path) -> dict[str, str]:
    """name -> SHA-256, from a shasum file."""
    rows = (
        line.split(maxsplit=1) for line in path.read_text().splitlines() if line.strip()
    )
    return {name.strip().lstrip("*"): digest for digest, name in rows}


def header_dates(path: Path) -> list[str]:
    """The date-generated lines of a GAF's header, in order."""
    out = []
    with gzip.open(path, "rt") as f:
        for line in f:
            if not line.startswith("!"):
                break
            m = re.match(r"!\s*date-generated:\s*(.+)", line)
            if m:
                out.append(m.group(1).strip())
    return out


def release(path, sums: dict[str, str]) -> dict:
    path = Path(path)
    key = path.as_posix()
    return {"file": key, "release": re.search(r"\d{4}-\d{2}-\d{2}", path.parent.name).group(0),
            "sha256": sums[key], "date_generated": header_dates(path)}  # fmt: skip


def fold_sizes(si: int, labels: np.ndarray, settings: dict) -> dict:
    """The fold sizes of the registered splits, from their seeds (no outcome is needed)."""
    n, seed, k = len(labels), settings["seed"], settings["folds"]
    rnd = {
        tuple(
            sorted(
                np.bincount(
                    cf.equal_folds(n, np.random.default_rng([seed, 40 + si, 400 + r]))
                )
            )
        )
        for r in range(settings["repeats"])
    }
    cd = [np.bincount(pv.shuffled_cluster_folds(labels, k, np.random.default_rng([seed, 40 + si, 300 + r])))
          for r in range(settings["repeats_rq1"])]  # fmt: skip
    return {"random_folds": [list(map(int, s)) for s in sorted(rnd)],
            "cluster_disjoint_smallest_fold": [int(min(c.min() for c in cd)), int(max(c.min() for c in cd))],
            "cluster_disjoint_largest_fold": [int(min(c.max() for c in cd)), int(max(c.max() for c in cd))]}  # fmt: skip


def per_screen(
    si, s, r, rows, syn, labels, sums, pp, v2, corum, table
) -> tuple[dict, float]:
    lst = gt.load_list(s)
    genes, scored = lst["gene"].tolist(), lst["scored"].to_numpy(bool)
    with np.load(RES / f"primary_{s}.npz") as z:
        p = {k: z[k] for k in z.files}
    with np.load(SEC / f"from_primary_{s}.npz") as z:
        close, rel = z["closeness"], z["reliability"]
    with np.load(SEC / f"corum_{s}.npz") as z:
        units = z["units"]
    assert list(p["genes"]) == genes, s
    ann = pv.by_node(genes, rows, syn)
    terms = np.array([len(d) for d in ann])
    assert np.array_equal(
        terms, np.rint(2 ** p["x"] - 1).astype(int)
    ), s  # x = log2(1 + terms)
    codes = Counter(c for d in ann for rs in d.values() for c, _ in rs)
    pheno = sum(all(c in PHENOTYPE for c, _ in rs) for d in ann for rs in d.values())
    g10 = json.loads((GATES / f"G10_{s}.json").read_text())["per_restriction"]
    g2 = json.loads((GATES / f"G2_{s}.json").read_text())
    assert pheno == g10["RQ3"]["pairs_removed"], s
    for q in ("RQ2", "RQ3"):
        assert int(p[f"lost_{q}"].sum()) == g10[q]["genes_losing_a_term"], (s, q)
    pre = Path(f"data/raw/go_archive/{g2['pre_screen_release']}/goa_human.gaf.gz")
    assert pre == gt.PRE[gt.GROUP[s]], s
    size = Counter(labels)
    go_rel = np.array([size[x] - 1 for x in labels])
    cx_rel = np.bincount(units)[units] - 1
    reg = release(GAF, sums)
    b = float(p["b_full"][scored].mean())
    for i, g in enumerate(genes):
        table.append([s, g, int(scored[i]), int(terms[i]), int(p["lost_RQ2"][i]), int(p["lost_RQ3"][i]),
                      int(p["no_early"][i]), round(float(close[i]), 6), int(labels[i]), int(go_rel[i]),
                      int(cx_rel[i]), round(float(rel[i]), 6), round(float(p["b_full"][i]), 6),
                      round(float(p["b_rnd"][i]), 6), round(float(p["b_cd"][i]), 6)])  # fmt: skip
    sd = v2["per_screen"][s]
    return {
        "genes": len(genes), "scored": int(scored.sum()), "public_date": g2["dates"]["public_date"],
        "prior": {
            "registered": reg, "base": release(gt.BASE, sums),
            "pre_screen": release(pre, sums) | {"last_release_before_public_date": g2["dates"]["matches"],
                                                 "next_release": g2["dates"]["next_release"]},
            "registered_release_later_than_public_date": reg["release"] > g2["dates"]["public_date"],
        },
        "evidence": {
            "rows": sum(codes.values()), "rows_by_code": dict(sorted(codes.items())), "pairs": int(terms.sum()),
            "codes_removed_by_RQ3": sorted(PHENOTYPE), "rows_with_those_codes": sum(codes[c] for c in PHENOTYPE),
            "pairs_supported_only_by_them": pheno, "genes_losing_a_term": g10["RQ3"]["genes_losing_a_term"],
        },
        "coverage": {"genes_with_a_term": int((terms > 0).sum()), "share": round(float((terms > 0).mean()), 6),
                     "terms_per_gene_quartiles": quartiles(terms),
                     "share_with_a_term_in_pre_screen_release_G2": g2["coverage"]},
        "closeness": {
            "largest_similarity_to_a_training_gene_quartiles": quartiles(close),
            **{f"share_above_{t}": round(float((close > t).mean()), 6) for t in LEVELS},
            "genes_with_a_GO_cluster_relative_in_screen": int((go_rel > 0).sum()),
            "genes_with_a_CORUM_unit_relative_in_screen": int((cx_rel > 0).sum()),
            "go_clusters": len(size), "corum": corum["per_screen"][s],
        },
        "timing": {
            "late_pairs_RQ2": g10["RQ2"]["pairs_removed"], "genes_with_a_late_pair": g10["RQ2"]["genes_losing_a_term"],
            "genes_without_an_early_pair": int(p["no_early"].sum()), "papers_behind_late_pairs": pp["RQ2"]["per_screen"][s],
            "papers_behind_phenotype_only_pairs": pp["RQ3"]["per_screen"][s],
            "second_dating": {"pmid_threshold": v2["thresholds"][gt.GROUP[s]],
                              "pairs_removed": sd["second_dating_pairs_removed"],
                              "genes_losing_a_term": sd["second_dating_genes_losing_a_term"]},
            "own_papers": v2["own_papers"][gt.GROUP[s]], "own_paper_pairs": sd["own_papers_pairs_removed"],
        },
        "attention": {"terms_per_gene_quartiles": quartiles(terms), "publication_count": "not computed"},
        "splits": fold_sizes(si, labels, r["settings"]),
        "results": {"B": round(b, 6), **{q: r[q]["per_screen"][s] for q in ("RQ1", "RQ2", "RQ3", "RQ4")}},
    }, b  # fmt: skip


def main() -> None:
    t0 = time.time()
    raw = (RES / "primary.json").read_bytes()
    assert (
        hashlib.sha256(raw).hexdigest() == s2.PRIMARY_SHA
    ), "primary.json is not the logged output"
    r = json.loads(raw)
    sums = sha_table(GATES / "INPUTS_step2.sha256")
    pp, v2, corum = (json.loads((SEC / f"{n}.json").read_text()) for n in ("papers_per_restriction", "rq2_versions", "corum"))  # fmt: skip
    rows, syn = gt._registered()
    labels, table, screens, bs = gt.union_clusters(), [], {}, []
    for si, s in enumerate(gt.SCREENS):
        screens[s], b = per_screen(
            si, s, r, rows, syn, labels[s], sums, pp, v2, corum, table
        )
        bs.append(b)
    assert (
        abs(np.mean(bs) - r["B"]["estimate"]) < 1e-6
    ), "the screens' B do not pool to the reported B"
    head = (RES / "logs" / "primary.log").read_text().splitlines()[0]
    out = {
        "item": "provenance card (methodology, section 3.12; Supplementary Data 1)",
        "produced": "after the results, from the files the analysis wrote; nothing is estimated anew",
        "code": {"primary_run": head.lstrip("# "), "primary_json_sha256": s2.PRIMARY_SHA,
                 "hash_list_step2_sha256": hashlib.sha256((GATES / "HASHES_step2.sha256").read_bytes()).hexdigest()},
        "nulls": {"definition": "each gene takes the terms of another gene from the same quintile of annotation count",
                  "draws_per_screen": r["settings"]["null_draws"], "seed": r["settings"]["seed"],
                  "streams": "numpy default_rng([seed, 40 + i]) for the i-th screen"},
        "splits": {"folds": r["settings"]["folds"], "random_fold_repeats": r["settings"]["repeats"],
                   "cluster_disjoint_repeats_RQ1": r["settings"]["repeats_rq1"],
                   "go_clusters": "average linkage on 1 - Jaccard similarity, cut at the registered height, on the union of the screens' genes"},
        "corum": {"file": "data/raw/corum/corum_human_5.3/corum_humanComplexes_5.3.txt",
                  "sha256": sha_table(Path("data/checksums.sha256"))["data/raw/corum/corum_human_5.3/corum_humanComplexes_5.3.txt"],
                  "complexes": corum["complexes"]},
        "pooled": {"B": r["B"], **{q: {k: r[q][k] for k in ("estimate", "ci95", "simultaneous", "decision", "claim", "in_family") if k in r[q]}
                                   for q in ("RQ1", "RQ2", "RQ3", "RQ4")}},
        "screens": screens, "gene_table": "provenance_card_genes.tsv", "seconds": round(time.time() - t0),
    }  # fmt: skip
    (RES / "provenance_card.json").write_text(
        json.dumps(out, indent=1, sort_keys=True) + "\n"
    )
    with open(RES / "provenance_card_genes.tsv", "w", newline="") as f:
        w = csv.writer(f, delimiter="\t", lineterminator="\n")
        w.writerow(COLUMNS)
        w.writerows(table)
    print(json.dumps({"rows": len(table), "seconds": out["seconds"]}))


if __name__ == "__main__":
    main()
