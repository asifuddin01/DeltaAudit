"""How well does each matched control reproduce the graph of the restriction? (pilot_amendment_4.md, E7)

Graph only: gene sets, GO and Jaccard similarity of the discovery screen. No response is read.
Run from the repo root: uv run python paper/analysis/control_balance.py
Writes paper/analysis/control_balance.json.
"""

import json
from collections import Counter, defaultdict
from pathlib import Path

import numpy as np
import provenance as pv
from graph_premise import MIN_J, TOP_K
from pilot import DS, SEED, load
from positive_controls import block_placebo, blocks, cases, control_graph

N_DRAWS = 10
NAMES = ("joint_loss", "pairs_touched", "removed_terms", "median_frequency", "mean_neighbours", "mean_similarity_20", "mean_similarity_20_affected", "overlap_20")  # fmt: skip


def joint_loss(full, g) -> tuple[float, int]:
    """Of the gene pairs that share a term removed in at least one of them, the share that lose it
    together, and their number."""
    by = defaultdict(list)
    for i, s in enumerate(full):
        for t in s:
            by[t].append(i)
    both = either = 0
    for t, idx in by.items():
        n, m = len(idx), sum(t not in g[i] for i in idx)
        both += m * (m - 1) // 2
        either += n * (n - 1) // 2 - (n - m) * (n - m - 1) // 2
    return both / max(either, 1), either


def describe(full, g, affected, freq, top_full) -> np.ndarray:
    """joint loss, gene pairs touched, removed terms, their median frequency, mean number of neighbours,
    mean similarity to the 20 nearest genes (all, affected), overlap of the 20 nearest with the full graph's.
    """
    s = pv.similarity(g)
    top = np.argpartition(-s - _tie(s.shape), TOP_K - 1, axis=1)[:, :TOP_K]
    share, touched = joint_loss(full, g)
    removed = [freq[t] for a, b in zip(full, g, strict=True) for t in a - b]
    best = -np.sort(-s, axis=1)[:, :TOP_K]
    overlap = np.mean([len(set(a) & set(b)) / TOP_K for a, b in zip(top, top_full, strict=True)])  # fmt: skip
    return np.array([share, touched, len(removed), np.median(removed), (s >= MIN_J).sum(axis=1).mean(), best.mean(), best[affected].mean(), overlap])  # fmt: skip


def _tie(shape):
    return 1e-9 * np.random.default_rng(0).random(shape)


def balance(w: dict, restricted, eligible) -> dict:
    """The table rows of one restriction, and how concentrated it is."""
    full, freq = w["full"], Counter(t for s in w["full"] for t in s)
    s0 = pv.similarity(full)
    top_full = np.argpartition(-s0 - _tie(s0.shape), TOP_K - 1, axis=1)[:, :TOP_K]
    kept = pv.sets_where(w["ann"], lambda r: not restricted(r))
    affected = np.array([len(a) > len(b) for a, b in zip(full, kept, strict=True)])
    real, cand = blocks(w["ann"], restricted)
    sizes = sorted((len(v) for v in real.values()), reverse=True)

    def placebo(rng):
        g = [set(s) for s in full]
        for i, t in block_placebo(real, cand, full, rng):
            g[i].discard(t)
        return g

    makers = {
        "I": lambda r: control_graph("I", full, kept, r, eligible),
        "F": lambda r: control_graph("F", full, kept, r, eligible),
        "block_placebo": placebo,
    }
    rows = {"restricted": describe(full, kept, affected, freq, top_full)}
    for k, make in makers.items():
        draws = [make(np.random.default_rng([SEED, 500 + i])) for i in range(N_DRAWS)]
        rows[k] = np.mean([describe(full, g, affected, freq, top_full) for g in draws], axis=0)  # fmt: skip
    ref = rows["restricted"][4]
    return {
        "papers": len(sizes), "papers_one_pair": sizes.count(1), "largest_blocks": sizes[:5],
        "share_of_five_largest": round(sum(sizes[:5]) / sum(sizes), 3), "affected_genes": int(affected.sum()),
        "unrestricted_neighbours": round(float((s0 >= MIN_J).sum(axis=1).mean()), 1),
    } | {
        k: {n: round(float(x), 4) for n, x in zip(NAMES, v, strict=True)} | {"neighbours_vs_restricted": round(float(v[4] / ref - 1), 4)}
        for k, v in rows.items()
    }  # fmt: skip


def main() -> None:
    w = load(DS)
    term, genes = Counter(t for s in w["full"] for t in s).most_common(1)[0]
    out = {"plan": "pilot_amendment_4.md", "screen": DS, "draws": N_DRAWS, "n_genes": len(w["full"]), "most_common": {"term": term, "genes": genes}, "cases": {}}  # fmt: skip
    for q, (restricted, eligible) in cases(w).items():
        out["cases"][q] = balance(w, restricted, eligible)
        for k, v in out["cases"][q].items():
            print(q, k, v)
    Path("paper/analysis/control_balance.json").write_text(json.dumps(out, indent=1) + "\n")  # fmt: skip


if __name__ == "__main__":
    main()
