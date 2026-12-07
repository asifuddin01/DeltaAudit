"""Gene lists and responses of the screens: pure functions, no file access (section 3.2, gate G9).

The discovery screen's 1,092 perturbations are exactly those of the authors' table with more than
50 genes changed (their Anderson-Darling count), more than 25 cells and a measured on-target
knockdown of more than 30% (`gene_rule.json`); the pilot kept the 1,070 of them with at least 30
cells. The same rule, read from the same columns, gives the genes of RPE1 and the genome-wide K562
screen. For screens without such a table the count of changed genes is replaced by a z test on
the gem-group z-normalized pseudobulk (`z_deg_counts`), at the threshold that agrees best with the
authors' count on the discovery screen (`strong_proxy.json`).
"""

import numpy as np
import pandas as pd
from scipy.stats import norm

MIN_DEG = 50  # more than this many genes changed
MIN_CELLS_STRONG = 25  # more than this many cells in the authors' table
MAX_FOLD = 0.7  # knockdown of more than 30%: remaining expression below 70% of control
MIN_CELLS = 30  # then at least this many cells, as in the pilot
Q = 0.05  # Benjamini-Hochberg level of the authors' count and of the z test
PROXY_DEG = 65  # z-test count with the best agreement on the discovery screen


def parse_label(label: str) -> tuple[str, str, str]:
    """'10023_ZC3H18_P1P2_ENSG00000158545' -> ('ZC3H18', 'P1P2', 'ENSG00000158545')."""
    parts = label.split("_")
    if len(parts) < 4:
        return label, "", ""
    return "_".join(parts[1:-2]), parts[-2], parts[-1]


def is_control(label: str) -> bool:
    return "non-targeting" in label.lower()


def strong(
    t: pd.DataFrame, deg: str = "anderson_darling_counts", min_deg: int = MIN_DEG
) -> np.ndarray:
    """The authors' strong perturbations, in the form that reproduces the discovery screen. For the
    Nadig screens: deg="z_deg_counts", min_deg=PROXY_DEG (section 3.2)."""
    fold = t["fold_expr"].to_numpy(float)
    measured = np.isfinite(fold) & (t["control_expr"].to_numpy(float) > 0)
    return (
        (t[deg].to_numpy(float) > min_deg)
        & (t["num_cells_filtered"].to_numpy(float) > MIN_CELLS_STRONG)
        & measured
        & (np.where(measured, fold, np.inf) < MAX_FOLD)
    )


def rows_for_nodes(genes, ok, cells, nodes) -> np.ndarray:
    """Each node's row: its strong row, or the strong row with the most cells (first on ties)."""
    genes, ok, cells = np.asarray(genes), np.asarray(ok, bool), np.asarray(cells, float)
    out = []
    for n in nodes:
        idx = np.flatnonzero((genes == n) & ok)
        if len(idx) == 0:
            raise ValueError(f"no strong row for {n}")
        out.append(int(idx[np.argmax(cells[idx])]))
    return np.array(out, dtype=int)


def finite_columns(x: np.ndarray) -> np.ndarray:
    return np.isfinite(x).all(axis=0)


def bh_count(p: np.ndarray, q: float = Q) -> int:
    """Number of rejections of Benjamini-Hochberg at level q (missing values are not tests)."""
    p = np.sort(p[np.isfinite(p)])
    m = len(p)
    hit = np.nonzero(p <= q * np.arange(1, m + 1) / max(m, 1))[0]
    return int(hit[-1] + 1) if len(hit) else 0


def z_deg_counts(
    x: np.ndarray, cells: np.ndarray, target_col: np.ndarray, q: float = Q
):
    """Per row of a z-normalized pseudobulk: genes whose mean z, times the square root of the
    number of cells, is significant by Benjamini-Hochberg at q; the target gene is left out.
    """
    out = np.zeros(len(x), dtype=int)
    for i in range(len(x)):
        p = 2 * norm.sf(np.abs(x[i] * np.sqrt(cells[i])))
        if target_col[i] >= 0:
            p[target_col[i]] = np.nan
        out[i] = bh_count(p, q)
    return out


def split_half(a: np.ndarray, b: np.ndarray, keep: np.ndarray) -> np.ndarray:
    """Per row: Pearson correlation of the two halves' mean profiles over the kept genes, corrected
    by Spearman-Brown to the whole (G7, HepG2 and Jurkat)."""
    out = np.empty(len(a))
    for i in range(len(a)):
        r = np.corrcoef(a[i, keep[i]], b[i, keep[i]])[0, 1]
        out[i] = 2 * r / (1 + r)
    return out


def pseudobulk_reliability(
    mean_z: np.ndarray, cells: np.ndarray, keep: np.ndarray
) -> np.ndarray:
    """Per row: 1 - 1/(n v), v the mean square of the kept genes' mean z-scores and 1/n the noise
    variance of a mean of n z-scores of variance one; the quantity that the corrected split-half
    correlation estimates (G7, RPE1 and the genome-wide K562 screen)."""
    v = np.array([np.mean(mean_z[i, keep[i]] ** 2) for i in range(len(mean_z))])
    return 1 - 1 / (np.asarray(cells, float) * v)
