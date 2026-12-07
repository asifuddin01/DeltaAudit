"""Why the matched control of the registered RQ2 test is unbalanced on the discovery screen (graph only).

The dry run of G10 found the matched removal 22% short of the restricted graph's neighbour pairs.
This describes the late pairs (evidence codes, with or without a PubMed id), the real blocks and the
block placebos of that restriction, and the neighbour pairs of each version of the control. No
response is read. Run in the device VM from the repo root:
  PYTHONPATH=src:paper/analysis python3 paper/analysis/rq2_archive_balance.py
Writes paper/analysis/rq2_archive_balance.json.
"""

import json
from collections import Counter
from pathlib import Path

import gates as gt
import numpy as np
import pandas as pd
import positive_controls as pc
import provenance as pv

OUT = Path(__file__).with_name("rq2_archive_balance.json")
ELECTRONIC = {"IEA"}


def main() -> None:
    meta = pd.read_parquet("data/processed/replogle_k562/meta.parquet")
    nodes = [t[0] for t in meta.loc[~meta["is_double"], "targets"]]
    gr = gt.graphs(nodes, "replogle")
    base, early, flagged = gr["base"], gr["early"], gr["flagged"]
    late_rows = [rs for d in flagged for rs in d.values() if rs[0][2]]
    codes = Counter(c for rs in late_rows for c, _, _ in rs)
    only_iea = sum(all(c in ELECTRONIC for c, _, _ in rs) for rs in late_rows)
    no_pmid = sum(all(p is None for _, p, _ in rs) for rs in late_rows)
    real, cand = pc.blocks(flagged, lambda r: r[2])
    sizes = sorted((len(v) for v in real.values()), reverse=True)
    out = {"late_pairs": len(late_rows), "late_pairs_only_electronic": only_iea,
           "late_pairs_without_pubmed_id": no_pmid, "late_row_codes_top": codes.most_common(8),
           "real_blocks": len(real), "largest_blocks": sizes[:5], "block_without_paper": len(real.get(0, [])),
           "candidate_papers": len(cand), "largest_candidate": max((len(v) for v in cand.values()), default=0)}  # fmt: skip
    rng = np.random.default_rng([gt.SEED, 1])
    flagged_pairs = pc.block_placebo(real, cand, base, rng)
    placebo = [set(s) for s in base]
    for i, t in flagged_pairs:
        placebo[i].discard(t)
    out["one_placebo_pairs_removed"] = len(flagged_pairs)
    out["neighbour_pairs"] = {
        "base": gt.pairs_above(base), "restricted_early": gt.pairs_above(early),
        "matched_removal_mean_of_5": float(np.mean([gt.pairs_above(pv.remove_matched(base, early, np.random.default_rng([gt.SEED, 900 + i]))) for i in range(5)])),
        "one_block_placebo": gt.pairs_above(placebo),
    }  # fmt: skip
    # the same with electronic (IEA) rows left out of the base graph
    keep = [
        {t for t, rs in d.items() if any(c not in ELECTRONIC for c, _, _ in rs)}
        for d in flagged
    ]
    early_ne = [e & k for e, k in zip(early, keep, strict=True)]
    out["without_electronic"] = {
        "base_pairs": int(sum(len(k) for k in keep)), "late_pairs": int(sum(len(k) - len(e) for k, e in zip(keep, early_ne, strict=True))),
        "restricted_early": gt.pairs_above(early_ne),
        "matched_removal_mean_of_5": float(np.mean([gt.pairs_above(pv.remove_matched(keep, early_ne, np.random.default_rng([gt.SEED, 900 + i]))) for i in range(5)])),
    }  # fmt: skip
    out["block_placebo_by_reference"] = by_reference()
    OUT.write_text(json.dumps(out, indent=1) + "\n")
    print(json.dumps(out, indent=1))


def block_fill(real, cand, full, rng, nearest: int = 10) -> set:
    """Like positive_controls.block_placebo, but each real block is copied by as many unused candidate
    blocks of the nearest shape as it takes to reach its number of pairs (graph-only prototype).
    """
    from collections import Counter as C

    freq = C(t for s in full for t in s)

    def shape(pairs):
        return (np.log(len(pairs)), np.mean([np.log(freq[t]) for _, t in pairs]))

    keys = sorted(cand)
    table, used = np.array([shape(cand[k]) for k in keys]), np.zeros(len(keys), bool)
    sizes_c = np.array([len(cand[k]) for k in keys])
    flagged, blocks = set(), [real[k] for k in sorted(real)]
    for j in rng.permutation(len(blocks)):
        need, got = len(blocks[j]), 0
        target = np.array(shape(blocks[j]))
        while got < need and not used.all():
            left = need - got
            want = np.array([np.log(left), target[1]])
            dist = np.abs(table - want).sum(axis=1)
            dist[used] = np.inf
            dist[sizes_c > left] = np.inf  # never more pairs than the block still needs
            if not np.isfinite(dist).any():
                break
            pick = int(rng.choice(np.argsort(dist, kind="stable")[:nearest]))
            used[pick] = True
            new = set(cand[keys[pick]]) - flagged
            flagged |= new
            got += len(new)
    return flagged


def by_reference() -> dict:
    """Option for the fallback of G10: block placebos keyed by the row's reference (its first PubMed
    id, or its GO_REF id when it has none), so that annotations without a paper form blocks by source
    instead of one block. Graph only."""
    import csv
    import gzip

    from graph_premise import ASPECTS

    meta = pd.read_parquet("data/processed/replogle_k562/meta.parquet")
    nodes = [t[0] for t in meta.loc[~meta["is_double"], "targets"]]
    gr = gt.graphs(nodes, "replogle")
    term_map, (_, syn) = gt._obo(), gt._base()
    index = {n: i for i, n in enumerate(nodes)}
    alias = {s: index[n] for s, n in syn.items() if n in index}
    ann = [dict() for _ in nodes]
    with gzip.open(gt.BASE, "rt", newline="") as f:
        for r in csv.reader(f, delimiter="\t", quoting=csv.QUOTE_NONE):
            if (
                not r
                or r[0].startswith("!")
                or "NOT" in r[3].split("|")
                or r[8] not in ASPECTS
            ):
                continue
            i = index.get(r[2], alias.get(r[2]) if r[2] not in index else None)
            if i is None:
                continue
            refs = r[5].split("|")
            pm = sorted(
                int(x[5:]) for x in refs if x[:5] == "PMID:" and x[5:].isdigit()
            )
            key = f"PMID:{pm[0]}" if pm else sorted(refs)[0]
            t = term_map.get(r[4], r[4])
            ann[i].setdefault(t, []).append((r[6], key, t not in gr["early"][i]))
    real, cand = pc.blocks(ann, lambda x: x[2])
    sizes = sorted((len(v) for v in real.values()), reverse=True)
    base, early = gr["base"], gr["early"]
    removed, neigh = [], []
    for k in range(5):
        rng = np.random.default_rng([gt.SEED, 10 + k])
        flagged = pc.block_placebo(real, cand, base, rng)
        placebo = [set(s) for s in base]
        for i, t in flagged:
            placebo[i].discard(t)
        removed.append(sum(len(a) - len(b) for a, b in zip(base, placebo, strict=True)))
        neigh.append(gt.pairs_above(placebo))
    filled_removed, filled_neigh = [], []
    for k in range(5):
        rng = np.random.default_rng([gt.SEED, 20 + k])
        flagged = block_fill(real, cand, base, rng)
        placebo = [set(s) for s in base]
        for i, t in flagged:
            placebo[i].discard(t)
        filled_removed.append(
            sum(len(a) - len(b) for a, b in zip(base, placebo, strict=True))
        )
        filled_neigh.append(gt.pairs_above(placebo))
    return {"filled_pairs_removed_mean_of_5": float(np.mean(filled_removed)),
            "filled_neighbour_pairs_mean_of_5": float(np.mean(filled_neigh)),
            "real_blocks": len(real), "largest_blocks": sizes[:5], "candidates": len(cand),
            "largest_candidate": max(len(v) for v in cand.values()),
            "placebo_pairs_removed_mean_of_5": float(np.mean(removed)),
            "placebo_neighbour_pairs_mean_of_5": float(np.mean(neigh)),
            "restricted_neighbour_pairs": gt.pairs_above(early)}  # fmt: skip


if __name__ == "__main__":
    main()
