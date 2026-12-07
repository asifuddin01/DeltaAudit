"""Outcome-free facts behind the research gap.

Reads the GO GAF, the perturbation metadata (targets only) and the registered split files.
It reads no expression data, no prediction and no score.

Run from the repo root: uv run python paper/analysis/graph_premise.py
Writes paper/analysis/graph_premise.json.
"""

import csv
import gzip
import json
from collections import Counter
from pathlib import Path

import numpy as np
import pandas as pd
from scipy.stats import spearmanr

from deltaaudit.data.go_graph import (
    jaccard_knn,
    jaccard_matrix,
    read_gaf,
    resolve,
    target_nodes,
)
from deltaaudit.eval.stats import go_clusters

GAF = Path("data/raw/go/go_human_gaf_2026-08-05/HUMAN-uniprot.gaf.gz")
ASPECTS = ["P", "F", "C"]
EXPERIMENTAL = {
    "EXP",
    "IDA",
    "IPI",
    "IMP",
    "IGI",
    "IEP",
    "HTP",
    "HDA",
    "HMP",
    "HGI",
    "HEP",
}
PHENOTYPE = {"IMP", "IGI", "HMP", "HGI"}
# PubMed ids of the screens, as listed by Europe PMC for their DOIs
SCREENS = {"replogle2022": "35688146", "norman2019": "31395745"}
THRESHOLDS = (0.3, 0.5)
# First PubMed id of the day after the preprint of each screen was posted (1st percentile of the ids
# created that day, E-utilities query "YYYY/MM/DD[crdt]", 2026-12-03). An annotation is "post-screen"
# when every PubMed id it cites is at or above this number. Rows without a PubMed id cannot be dated
# this way, so shares are lower bounds.
PREPRINT = {
    "replogle_k562": ("2021-12-17", 34920475),
    "norman": ("2019-04-07", 30954041),
}
EXAMPLE = (
    "CINP"  # named in the screen paper as having no earlier link to ribosome biogenesis
)
TOP_K, MIN_J, CUT = 20, 0.1, 0.8  # the registered graph and cluster settings


def gaf_facts() -> tuple[set[str], dict]:
    codes, years, cites = Counter(), Counter(), Counter()
    with gzip.open(GAF, "rt") as f:
        for r in csv.reader(f, delimiter="\t", quoting=csv.QUOTE_NONE):
            if not r or r[0].startswith("!"):
                continue
            codes[r[6]] += 1
            years[r[13][:4]] += 1
            for k, pmid in SCREENS.items():
                cites[k] += f"PMID:{pmid}" in r[5].split("|")
    return set(codes), {
        "n_annotations": sum(codes.values()),
        "share_by_evidence": {
            k: round(v / sum(codes.values()), 4) for k, v in codes.most_common(8)
        },
        "share_dated_in_release_year": round(years["2026"] / sum(years.values()), 4),
        "annotations_citing_the_screen": {k: int(cites[k]) for k in SCREENS},
    }


def pmids(row: list[str]) -> list[int]:
    return [
        int(x[5:])
        for x in row[5].split("|")
        if x.startswith("PMID:") and x[5:].isdigit()
    ]


def read_dated(
    first_post: int | None,
) -> tuple[dict[str, set[str]], dict[str, str], dict]:
    """As read_gaf (all aspects, no evidence filter), optionally without post-screen rows."""
    terms, syn, n = {}, {}, Counter()
    with gzip.open(GAF, "rt", newline="") as f:
        for r in csv.reader(f, delimiter="\t", quoting=csv.QUOTE_NONE):
            if (
                not r
                or r[0].startswith("!")
                or "NOT" in r[3].split("|")
                or r[8] not in ASPECTS
            ):
                continue
            ids = pmids(r)
            post = first_post is not None and bool(ids) and min(ids) >= first_post
            n.update(rows=1, with_pmid=bool(ids), post_screen=post)
            if post:
                continue
            terms.setdefault(r[2], set()).add(r[4])
            for s in filter(None, r[10].split("|")):
                syn.setdefault(s, set()).add(r[2])
    return (
        terms,
        {s: next(iter(v)) for s, v in syn.items() if len(v) == 1 and s not in terms},
        dict(n),
    )


def edges(a) -> set[tuple[int, int]]:
    return set(zip(*(x.tolist() for x in a.nonzero()), strict=True))


def post_screen(ds: str, nodes: list[str]) -> dict:
    """How much of the current graph rests only on papers indexed after the screen's preprint."""
    day, first = PREPRINT[ds]
    (ta, sa, _), (tb, sb, n) = read_dated(None), read_dated(first)
    full, dated = resolve(nodes, ta, sa)[0], resolve(nodes, tb, sb)[0]
    ga, gb = jaccard_knn(full, TOP_K, MIN_J), jaccard_knn(dated, TOP_K, MIN_J)
    ea, eb = edges(ga), edges(gb)
    out = {
        "preprint_posted": day, "first_post_screen_pmid": first,
        "share_of_rows_with_pmid": round(n["with_pmid"] / n["rows"], 3),
        "share_of_pmid_rows_post_screen": round(n["post_screen"] / n["with_pmid"], 3),
        "share_of_targets_with_a_post_screen_term": round(float(np.mean([x != y for x, y in zip(full, dated, strict=True)])), 3),
        "share_of_current_edges_kept": round(len(ea & eb) / len(ea), 3),
    }  # fmt: skip
    if EXAMPLE in nodes:
        i = nodes.index(EXAMPLE)

        def top(g, k: int = 3) -> list[str]:
            row = g[i].toarray().ravel()
            return [nodes[j] for j in np.argsort(-row, kind="stable")[:k] if row[j] > 0]

        out["example"] = {"gene": EXAMPLE, "n_terms": len(full[i]), "n_terms_dated": len(dated[i]), "neighbours": top(ga), "neighbours_dated": top(gb)}  # fmt: skip
    return out


def attention(nodes: list[str]) -> dict:
    """How unevenly the targets are annotated, and how annotation relates to graph similarity."""
    terms, syn = read_gaf(GAF, ASPECTS, [])
    ts, _ = resolve(nodes, terms, syn)
    n = np.sort(np.array([len(t) for t in ts]))
    jac = jaccard_matrix(ts)
    np.fill_diagonal(jac, 0)
    k = len(n)
    gini = float((2 * np.arange(1, k + 1) - k - 1) @ n / (k * n.sum()))
    return {
        "terms_per_target": {"q25": float(np.quantile(n, 0.25)), "median": float(np.median(n)), "q75": float(np.quantile(n, 0.75)), "max": int(n[-1])},
        "gini_of_terms_per_target": round(gini, 3),
        "spearman_terms_vs_max_jaccard": round(float(spearmanr([len(t) for t in ts], jac.max(axis=1)).statistic), 3),
    }  # fmt: skip


def evidence_graphs(nodes: list[str], codes: set[str]) -> dict:
    sets = {
        "all": (ASPECTS, set()), "no_electronic": (ASPECTS, {"IEA"}), "experimental_only": (ASPECTS, codes - EXPERIMENTAL),
        "electronic_only": (ASPECTS, codes - {"IEA"}), "no_physical_interaction": (ASPECTS, {"IPI"}),
        "no_phenotype_or_genetic": (ASPECTS, PHENOTYPE), "phylogenetic_only": (ASPECTS, codes - {"IBA"}),
        "process_only": (["P"], set()), "function_only": (["F"], set()), "component_only": (["C"], set()),
        "phenotype_or_genetic_only": (ASPECTS, codes - PHENOTYPE), "physical_only": (ASPECTS, codes - {"IPI"}),
    }  # fmt: skip
    out, base = {}, None
    for k, (asp, ex) in sets.items():
        terms, syn = read_gaf(GAF, asp, sorted(ex))
        ts, _ = resolve(nodes, terms, syn)
        a = jaccard_knn(ts, TOP_K, MIN_J)
        e = edges(a)
        base = e if base is None else base
        out[k] = {
            "n_annotated": int(sum(map(bool, ts))), "n_with_edge": int((np.diff(a.indptr) > 0).sum()), "n_edges": len(e) // 2,
            "share_of_edges_in_full_graph": round(len(e & base) / max(len(e), 1), 3), "median_terms": float(np.median([len(t) for t in ts])),
        }  # fmt: skip
    return out


def cluster_disjoint(jac: np.ndarray, lab: np.ndarray, k: int = 5) -> dict:
    """The same distances if whole GO clusters were held out (largest cluster first, into the smallest fold)."""
    fold_of, size = {}, [0] * k
    for c, n in Counter(lab.tolist()).most_common():
        f = size.index(min(size))
        fold_of[c], size[f] = f, size[f] + n
    fold = np.array([fold_of[c] for c in lab.tolist()])
    b = np.concatenate(
        [jac[np.ix_(fold == f, fold != f)].max(axis=1) for f in range(k)]
    )
    return {
        "median_max_jaccard_to_training": round(float(np.median(b)), 3), "q95": round(float(np.quantile(b, 0.95)), 3),
        "share_at_0.5": round(float((b >= 0.5).mean()), 3), "share_with_a_training_gene_at_min_jaccard": round(float((b >= MIN_J).mean()), 3),
        "smallest_fold": int(min(size)), "largest_fold": int(max(size)),
    }  # fmt: skip


def proximity(ds: str, meta: pd.DataFrame, nodes: list[str]) -> dict:
    """How close each held-out target is to its fold's training targets in GO (registered random splits)."""
    terms, syn = read_gaf(GAF, ASPECTS, [])
    ts, _ = resolve(nodes, terms, syn)
    jac = jaccard_matrix(ts)
    np.fill_diagonal(jac, 0)
    lab, idx = go_clusters(ts, CUT), {n: i for i, n in enumerate(nodes)}
    node = lambda c: idx[meta.at[c, "targets"][0]]  # noqa: E731
    best, shared = [], []
    for f in sorted(Path(f"data/splits/{ds}").glob("fold_*.json")):
        s = json.loads(f.read_text())
        tr, te = [node(c) for c in s["train"] + s["val"]], [node(c) for c in s["test"]]
        best += jac[np.ix_(te, tr)].max(axis=1).tolist()
        seen = set(lab[tr])
        shared += [lab[i] in seen for i in te]
    b, sizes = np.array(best), np.array(sorted(Counter(lab).values(), reverse=True))
    return {
        "n_held_out": len(b),
        "max_jaccard_to_training": {f"q{int(q * 100):02d}": round(float(np.quantile(b, q)), 3) for q in (0.05, 0.25, 0.5, 0.75, 0.95)},
        "share_with_training_gene_at_jaccard": {str(t): round(float((b >= t).mean()), 3) for t in THRESHOLDS},
        "share_in_same_cluster_as_training_gene": round(float(np.mean(shared)), 3),
        "cluster_disjoint": cluster_disjoint(jac, np.asarray(lab)),
        "clusters": {"n": int(len(sizes)), "largest": int(sizes[0]), "n_singletons": int((sizes == 1).sum()),
                     "share_of_genes_in_five_largest": round(float(sizes[:5].sum() / sizes.sum()), 3),
                     "effective_n": round(float(sizes.sum() ** 2 / (sizes**2).sum()), 1)},
    }  # fmt: skip


def main() -> None:
    codes, gaf = gaf_facts()
    out = {
        "go_release": "2026-08-05",
        "gaf": gaf,
        "settings": {"top_k": TOP_K, "min_jaccard": MIN_J, "cluster_cut": CUT},
        "datasets": {},
    }
    for ds in ("replogle_k562", "norman"):
        meta = pd.read_parquet(
            f"data/processed/{ds}/meta.parquet",
            columns=["condition", "targets", "is_double"],
        ).set_index("condition", drop=False)
        nodes = target_nodes(meta)
        out["datasets"][ds] = {
            "n_targets": len(nodes), "proximity": proximity(ds, meta, nodes), "post_screen": post_screen(ds, nodes),
            "attention": attention(nodes), "evidence_graphs": evidence_graphs(nodes, codes),
        }  # fmt: skip
    Path("paper/analysis/graph_premise.json").write_text(
        json.dumps(out, indent=2) + "\n"
    )


if __name__ == "__main__":
    main()
