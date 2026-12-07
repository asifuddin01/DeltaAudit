"""Can the authors' count of changed genes be recovered from a z-normalized pseudobulk? (G9)

Discovery screen only. HepG2 and Jurkat come as single cells without the authors' per-perturbation
table, so their "more than 50 genes changed" cannot be read from metadata. This checks whether a
count computed from the gem-group z-normalized pseudobulk (`screens.z_deg_counts`: a z test per
gene on the mean z-score times the square root of the number of cells, Benjamini-Hochberg at 5%
within each perturbation, the target gene left out) reproduces the authors' Anderson-Darling count,
and at which threshold the strong rule (`screens.strong`) is reproduced best.
Reads the discovery screen's z-normalized pseudobulk (all rows) and its obs; no prediction, no
prior, no contrast. Run on the Mac from the repo root:
  PYTHONPATH=paper/analysis .venv/bin/python paper/analysis/strong_proxy.py
Writes paper/analysis/strong_proxy.json.
"""

import json
from pathlib import Path

import anndata as ad
import numpy as np
import screens as sc
from gene_rule import BULK
from scipy.stats import spearmanr

OUT = Path(__file__).with_name("strong_proxy.json")
THRESHOLDS = (25, *range(50, 125, 5), 150, 200, 300, 500)


def agreement(a: np.ndarray, b: np.ndarray) -> dict:
    return {"both": int((a & b).sum()), "proxy_only": int((a & ~b).sum()),
            "authors_only": int((~a & b).sum()), "neither": int((~a & ~b).sum()),
            "jaccard": round(float((a & b).sum() / max(1, (a | b).sum())), 4)}  # fmt: skip


def main() -> None:
    a = ad.read_h5ad(BULK, backed="r")
    obs = a.obs.copy()
    x = np.asarray(a.X[:], dtype=np.float64)
    col = {g: j for j, g in enumerate(a.var["gene_name"].astype(str))}
    labels = obs.index.astype(str)
    target = np.array([col.get(sc.parse_label(t)[0], -1) for t in labels])
    cells = obs["num_cells_filtered"].to_numpy(float)
    counts = sc.z_deg_counts(x, cells, target)
    ad_n = obs["anderson_darling_counts"].to_numpy(float)
    rows = ~np.array([sc.is_control(t) for t in labels])
    authors = sc.strong(obs)
    out = {
        "rows": int(rows.sum()),
        "spearman_proxy_vs_ad": round(float(spearmanr(counts[rows], ad_n[rows])[0]), 4),
        "by_threshold": {},
    }
    for c in THRESHOLDS:
        proxy = obs.assign(z_deg_counts=counts)
        via_z = sc.strong(proxy, deg="z_deg_counts") if c == sc.MIN_DEG else None
        kd_cells = sc.strong(obs.assign(anderson_darling_counts=np.inf))
        out["by_threshold"][str(c)] = {
            "deg_rule": agreement((counts > c)[rows], (ad_n > sc.MIN_DEG)[rows]),
            "strong_rule": agreement(((counts > c) & kd_cells)[rows], authors[rows]),
        }
        if via_z is not None:  # the same as the line above at the authors' threshold
            assert (via_z == ((counts > c) & kd_cells)).all()
    best = max(
        out["by_threshold"],
        key=lambda c: out["by_threshold"][c]["strong_rule"]["jaccard"],
    )
    out["best_threshold_strong_rule"] = int(best)
    out["note"] = "threshold c: a perturbation counts as changing more than c genes; knockdown and cells as the authors' table; chosen by agreement with the authors' strong rule on the discovery screen"  # fmt: skip
    OUT.write_text(json.dumps(out, indent=1) + "\n")
    print(json.dumps({k: v for k, v in out.items() if k != "by_threshold"}, indent=1))


if __name__ == "__main__":
    main()
