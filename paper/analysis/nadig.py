"""Pseudobulk of gem-group z-normalized expression for the Nadig screens (HepG2, Jurkat), made from
their single cells as the authors' pseudobulks of the Replogle screens are made (section 3.2), and the
per-perturbation table that gate G9 reads.

- Cells: a control cell is one whose perturbation is "control" or whose label is non-targeting; a
  perturbed cell has exactly one perturbation. Cells of a gem group with fewer than two control cells
  are left out (their number is reported).
- Each cell's counts are scaled to TARGET counts in total; each gene is z-scored against the control
  cells of the same gem group (mean and standard deviation with ddof=1), and a gene whose control cells
  of a gem group do not vary gets z = 0 there. The pseudobulk of a perturbation is the mean z-score of
  its cells.
- The table, one row per single perturbation: its cells (num_cells_filtered), the mean scaled
  expression of its target in all control cells (control_expr) and in its cells over that
  (fold_expr; not measured where the target is not a measured gene or control_expr is 0), and the
  z-test count of changed genes (screens.z_deg_counts, target left out).
- Halves for G7: each perturbation's cells are split at random into two halves (seeded, one draw per
  perturbation in sorted order, the first half one larger if the number is odd).

Pure functions and `pseudobulk`, which reads the expression matrix through a function in chunks of
cells, so that a screen never has to fit in memory. Tests: tests/test_nadig.py.
Run on the Mac, after step 1 of the registration, from the repo root:
  PYTHONPATH=src:paper/analysis caffeinate -i .venv/bin/python paper/analysis/nadig.py hepg2
Writes data/processed/nadig_<screen>/pseudobulk.npz (outcomes, never opened by hand before the
addendum) and paper/analysis/gates/nadig_<screen>_table.csv (the table that G9 reads).
"""

import json
import sys
import time
from pathlib import Path

import numpy as np
import pandas as pd
import screens as sc

TARGET = 1e4  # counts per cell after scaling; z-scores and knockdown ratios do not depend on it
SEED = 20261203
CHUNK = 4096
FILES = {
    "hepg2": Path(
        "data/raw/nadig_hepg2/NadigOConner2024_hepg2/NadigOConner2024_hepg2.h5ad"
    ),
    "jurkat": Path(
        "data/raw/nadig_jurkat/NadigOConner2024_jurkat/NadigOConner2024_jurkat.h5ad"
    ),
}


def scale(x: np.ndarray, target: float = TARGET) -> np.ndarray:
    tot = x.sum(axis=1, keepdims=True)
    return np.divide(x * target, tot, out=np.zeros_like(x, dtype=float), where=tot > 0)


def control_sums(
    x, group, control, groups
) -> tuple[np.ndarray, np.ndarray, np.ndarray]:
    """Per gem group (in the order of `groups`): sums and sums of squares of the control cells, and
    their number."""
    sums, sq = np.zeros((len(groups), x.shape[1])), np.zeros((len(groups), x.shape[1]))
    n = np.zeros(len(groups), dtype=int)
    for k, g in enumerate(groups):
        rows = x[(group == g) & control]
        sums[k], sq[k], n[k] = rows.sum(axis=0), (rows**2).sum(axis=0), len(rows)
    return sums, sq, n


def control_moments(sums, sq, n) -> tuple[np.ndarray, np.ndarray, np.ndarray]:
    """Mean and standard deviation (ddof=1) per gem group; zero where controls do not vary."""
    nn = np.maximum(n, 1)[:, None]
    mean = sums / nn
    var = (sq - nn * mean**2) / np.maximum(n - 1, 1)[:, None]
    sd = np.sqrt(np.clip(var, 0.0, None))
    sd[sd <= 1e-9 * (np.abs(mean) + 1)] = 0.0
    return mean, sd, n


def zscore(
    x: np.ndarray, gidx: np.ndarray, mean: np.ndarray, sd: np.ndarray
) -> np.ndarray:
    mu, s = mean[gidx], sd[gidx]
    return np.divide(x - mu, s, out=np.zeros_like(x, dtype=float), where=s > 0)


def halves(labels: np.ndarray, single: np.ndarray, seed: int) -> np.ndarray:
    """True for the cells of each single perturbation's first half."""
    rng, first = np.random.default_rng(seed), np.zeros(len(labels), bool)
    for lab in sorted(set(labels[single])):
        idx = np.flatnonzero(single & (labels == lab))
        first[idx[rng.permutation(len(idx))[: (len(idx) + 1) // 2]]] = True
    return first


def pseudobulk(
    read, obs: pd.DataFrame, genes, chunk: int = CHUNK, seed: int = SEED
) -> dict:
    """Two passes over the cells: control moments per gem group, then the per-perturbation means."""
    labels = obs["gene_transcript"].astype(str).to_numpy()
    pert = obs["perturbation"].astype(str).to_numpy()
    control = (pert == "control") | np.array([sc.is_control(x) for x in labels])
    single = ~control & (obs["nperts"].to_numpy() == 1)
    group = obs["batch"].to_numpy()
    groups = sorted(set(group))
    n_cells, n_genes, col = len(obs), len(genes), {g: j for j, g in enumerate(genes)}
    sums, sq, n = np.zeros((len(groups), n_genes)), np.zeros((len(groups), n_genes)), np.zeros(len(groups), int)  # fmt: skip
    for i in range(0, n_cells, chunk):
        j = min(i + chunk, n_cells)
        part = control_sums(scale(np.asarray(read(i, j), float)), group[i:j], control[i:j], groups)  # fmt: skip
        sums, sq, n = sums + part[0], sq + part[1], n + part[2]
    mean, sd, _ = control_moments(sums, sq, n)
    usable_group = n >= 2
    gidx_all = np.searchsorted(groups, group)
    use = single & usable_group[gidx_all]
    order = sorted(set(labels[use]))
    lidx = {lab: k for k, lab in enumerate(order)}
    first = halves(labels, use, seed)
    total = np.zeros((len(order), n_genes))
    part_a, part_b = np.zeros_like(total), np.zeros_like(total)
    count, count_a = np.zeros(len(order), int), np.zeros(len(order), int)
    target = np.array([col.get(sc.parse_label(lab)[0], -1) for lab in order])
    t_sum = np.zeros(len(order))
    for i in range(0, n_cells, chunk):
        j = min(i + chunk, n_cells)
        rows = np.flatnonzero(use[i:j])
        if len(rows) == 0:
            continue
        s = scale(np.asarray(read(i, j), float))[rows]
        z = zscore(s, gidx_all[i:j][rows], mean, sd)
        k = np.array([lidx[x] for x in labels[i:j][rows]])
        a = first[i:j][rows]
        np.add.at(total, k, z)
        np.add.at(part_a, k[a], z[a])
        np.add.at(count, k, 1)
        np.add.at(count_a, k[a], 1)
        tk = target[k]
        has = tk >= 0
        np.add.at(t_sum, k[has], s[has, tk[has]])
    count_b = count - count_a
    part_b = total - part_a
    ctrl_n = n[usable_group].sum()
    ctrl_expr_all = sums[usable_group].sum(axis=0) / max(ctrl_n, 1)
    control_expr = np.where(target >= 0, ctrl_expr_all[np.maximum(target, 0)], np.nan)
    with np.errstate(divide="ignore", invalid="ignore"):
        fold = np.where(control_expr > 0, (t_sum / count) / control_expr, np.nan)
    mean_z = total / count[:, None]
    table = pd.DataFrame({
        "label": order, "gene": [sc.parse_label(x)[0] for x in order], "num_cells_filtered": count,
        "control_expr": control_expr, "fold_expr": fold,
        "z_deg_counts": sc.z_deg_counts(mean_z, count.astype(float), target),
    })  # fmt: skip
    return {
        "table": table, "mean_z": mean_z, "half_a": part_a / np.maximum(count_a, 1)[:, None],
        "half_b": part_b / np.maximum(count_b, 1)[:, None], "n_half": np.column_stack([count_a, count_b]),
        "genes": np.asarray(genes), "facts": {
            "cells": int(n_cells), "control_cells": int(control.sum()), "single_cells": int(single.sum()),
            "gem_groups": len(groups), "gem_groups_without_two_controls": int((~usable_group).sum()),
            "single_cells_left_out_by_group": int((single & ~usable_group[gidx_all]).sum()),
            "perturbations": len(order), "targets_not_measured": int((target < 0).sum()),
        },
    }  # fmt: skip


def main(screen: str) -> None:
    import anndata as ad

    t0, a = time.time(), ad.read_h5ad(FILES[screen], backed="r")
    genes = a.var["gene_name"].astype(str).to_numpy() if "gene_name" in a.var else a.var_names.to_numpy()  # fmt: skip
    first = np.asarray(a.X[:64], float)
    if not np.allclose(first, np.round(first)):
        sys.exit(f"{screen}: the matrix does not hold counts; stopped (section 3.2)")
    res = pseudobulk(lambda i, j: a.X[i:j], a.obs, genes)
    out = Path("data/processed") / f"nadig_{screen}"
    out.mkdir(parents=True, exist_ok=True)
    np.savez_compressed(out / "pseudobulk.npz", labels=res["table"]["label"].to_numpy(), genes=res["genes"],
                        mean_z=res["mean_z"].astype(np.float32), half_a=res["half_a"].astype(np.float32),
                        half_b=res["half_b"].astype(np.float32), n_half=res["n_half"])  # fmt: skip
    gates = Path("paper/analysis/gates")
    gates.mkdir(exist_ok=True)
    res["table"].to_csv(gates / f"nadig_{screen}_table.csv", index=False)
    facts = res["facts"] | {"seconds": round(time.time() - t0)}
    (gates / f"nadig_{screen}_facts.json").write_text(
        json.dumps(facts, indent=1) + "\n"
    )
    print(json.dumps(facts, indent=1))  # counts of cells and groups only


if __name__ == "__main__":
    main(sys.argv[1])
