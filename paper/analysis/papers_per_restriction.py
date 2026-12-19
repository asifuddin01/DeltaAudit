"""Papers behind the registered RQ2 and RQ3 restrictions.

Plan, section 3.13, threat "Few papers carry the late or restricted terms": "number of papers and the
share of the largest are reported with every result". This registered reporting item was not produced
before the manuscript; it is computed here, late (2026-12-18), from the GO graphs and the gene lists
alone, no outcome being read, for each confirmatory screen and for the genes of all the screens that
share a restriction (RQ2: each date group; RQ3: the four screens).

RQ2: the late pairs of the base graph, keyed as the block-matched control keys them (Amendment 10: the
smallest PubMed id among a pair's rows, otherwise its smallest other reference, such as a GO_REF).
RQ3: the pairs all of whose rows in the registered release carry IMP, IGI, HMP or HGI evidence, keyed by
their smallest PubMed id, as RQ3's block placebos key them (0 for a pair without one).

  PYTHONPATH=src:paper/analysis .venv/bin/python -B paper/analysis/papers_per_restriction.py
"""

import json
import time
from collections import Counter

OUT_NAME = "papers_per_restriction.json"


def concentration(pairs_by_paper: Counter, without_paper: int) -> dict:
    """How many papers carry a restriction's pairs, and the share of its pairs that the largest carry."""
    total = sum(pairs_by_paper.values()) + without_paper
    sizes = sorted(pairs_by_paper.values(), reverse=True)
    return {"pairs": total, "papers": len(sizes), "pairs_without_a_paper": without_paper,
            "papers_with_one_pair": sizes.count(1), "largest_paper_pairs": sizes[0] if sizes else 0,
            "share_of_largest": sizes[0] / total if sizes else 0.0,
            "share_of_five_largest": sum(sizes[:5]) / total if total else 0.0}  # fmt: skip


def rq2(real: dict) -> dict:
    """RQ2's blocks are keyed "PMID:<id>" or by another reference (a GO_REF or a database key)."""
    papers = Counter({k: len(v) for k, v in real.items() if k.startswith("PMID:")})
    other = Counter({k: len(v) for k, v in real.items() if not k.startswith("PMID:")})
    out = concentration(papers, sum(other.values()))
    top = other.most_common(1)
    return out | {"other_references": len(other), "largest_other_reference": top[0][0] if top else None,
                  "share_of_largest_other_reference": top[0][1] / out["pairs"] if top else 0.0}  # fmt: skip


def rq3(real: dict) -> dict:
    """RQ3's blocks are keyed (paper, GO aspect); one paper's aspects are merged."""
    papers: Counter = Counter()
    without = 0
    for (p, _), pairs in real.items():
        if p == 0:
            without += len(pairs)
        else:
            papers[p] += len(pairs)
    return concentration(papers, without)


def codes_of(flagged: list[dict], reference) -> dict:
    """Evidence codes of the late rows that cite `reference`, with their numbers."""
    return dict(
        Counter(
            c
            for d in flagged
            for rs in d.values()
            for c, k, late in rs
            if late and k == reference
        ).most_common()
    )


def main() -> None:
    import confirmatory as cf
    import gates as gt
    import provenance as pv
    from graph_premise import GAF, PHENOTYPE

    t0 = time.time()
    lists = {s: gt.load_list(s) for s in gt.SCREENS}
    nodes = {s: lists[s]["gene"].tolist() for s in gt.SCREENS}
    union = sorted(set().union(*nodes.values()))
    rows, syn = gt._registered()
    ann_u, aspect = pv.by_node(union, rows, syn), cf.term_aspects(GAF)
    index_u = {n: i for i, n in enumerate(union)}
    out: dict = {"item": "plan section 3.13: papers behind each RQ2 and RQ3 restriction, with the share of the largest",
                 "registered_item_produced_late": True, "outcomes_read": False, "RQ2": {"per_screen": {}, "per_date_group": {}},
                 "RQ3": {"per_screen": {}}}  # fmt: skip
    for g in cf.GROUPS:
        gn = sorted(set().union(*(nodes[s] for s in gt.SCREENS if gt.GROUP[s] == g)))
        gr = gt.graphs(gn, g)
        out["RQ2"]["per_date_group"][g] = rq2(gr["real"]) | {
            "screens": [s for s in gt.SCREENS if gt.GROUP[s] == g]
        }
        index = {n: i for i, n in enumerate(gn)}
        for s in (s for s in gt.SCREENS if gt.GROUP[s] == g):
            flagged = [gr["flagged"][index[n]] for n in nodes[s]]
            out["RQ2"]["per_screen"][s] = v = rq2(
                pv.blocks_by_reference(flagged, lambda r: r[2])[0]
            )
            v["largest_other_reference_codes"] = codes_of(
                flagged, v["largest_other_reference"]
            )
    for s in gt.SCREENS:
        ann = [ann_u[index_u[n]] for n in nodes[s]]
        out["RQ3"]["per_screen"][s] = rq3(
            cf.aspect_blocks(ann, lambda r: r[0] in PHENOTYPE, aspect)[0]
        )
    out["RQ3"]["all_screens"] = rq3(
        cf.aspect_blocks(ann_u, lambda r: r[0] in PHENOTYPE, aspect)[0]
    )
    # the restrictions counted here are the registered ones: their sizes equal gate G10's
    for s in gt.SCREENS:
        g10 = json.loads((gt.OUT / f"G10_{s}.json").read_text())["per_restriction"]
        for q in ("RQ2", "RQ3"):
            assert out[q]["per_screen"][s]["pairs"] == g10[q]["pairs_removed"], (q, s)
    out["sizes_equal_gate_G10"] = True
    out["seconds"] = round(time.time() - t0)
    path = cf.OUT / "secondary" / OUT_NAME
    path.write_text(json.dumps(out, indent=1) + "\n")
    for q in ("RQ2", "RQ3"):
        for s, v in out[q]["per_screen"].items():
            print(q, s, v["pairs"], "pairs,", v["papers"], "papers, largest", f"{v['share_of_largest']:.1%}",
                  "five largest", f"{v['share_of_five_largest']:.1%}", "without a paper", v["pairs_without_a_paper"])  # fmt: skip
    print("wrote", path, out["seconds"], "s")


if __name__ == "__main__":
    main()
