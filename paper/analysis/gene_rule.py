"""Which rule gives the discovery screen's genes? (G9; discovery screen only, metadata only)

GEARS kept 1,092 of the K562 essential screen's perturbations. This compares them with the
authors' own per-perturbation table (obs of K562_essential_normalized_bulk_01.h5ad: targets,
transcripts, cell counts, knockdown and the authors' tests), so that the rule of section 3.2 can
say what "as for the discovery screen" means before any confirmatory metadata is opened.
Only obs is read; the expression matrix is not touched.
Run on the Mac from the repo root: PYTHONPATH=paper/analysis .venv/bin/python paper/analysis/gene_rule.py
Writes paper/analysis/gene_rule.json.
"""

import json
from pathlib import Path

import anndata as ad
import numpy as np
import pandas as pd

BULK = Path("data/raw/replogle_k562_essential_bulk/K562_essential_normalized_bulk_01/K562_essential_normalized_bulk_01.h5ad")  # fmt: skip
META = Path("data/processed/replogle_k562/meta.parquet")
GEARS = Path("data/raw/replogle_k562/gears_replogle_k562_essential/extracted/replogle_k562_essential/perturb_processed.h5ad")  # fmt: skip
OUT = Path(__file__).with_name("gene_rule.json")


def parse(label: str) -> tuple[str, str, str]:
    """'10023_ZC3H18_P1P2_ENSG00000158545' -> ('ZC3H18', 'P1P2', 'ENSG00000158545')."""
    parts = label.split("_")
    if len(parts) < 4:
        return label, "", ""
    return "_".join(parts[1:-2]), parts[-2], parts[-1]


def confusion(pred: np.ndarray, truth: np.ndarray) -> dict:
    tp = int((pred & truth).sum())
    return {"kept": int(pred.sum()), "both": tp, "rule_only": int((pred & ~truth).sum()),
            "gears_only": int((~pred & truth).sum()),
            "jaccard": round(tp / max(1, int((pred | truth).sum())), 4)}  # fmt: skip


def bh(p: np.ndarray) -> np.ndarray:
    order = np.argsort(p)
    ranked = p[order] * len(p) / np.arange(1, len(p) + 1)
    q = np.minimum.accumulate(ranked[::-1])[::-1]
    out = np.empty_like(q)
    out[order] = np.minimum(q, 1.0)
    return out


def main() -> None:
    obs = ad.read_h5ad(BULK, backed="r").obs.copy()
    obs.index.name = "gene_transcript"
    obs = obs.reset_index()
    parsed = obs["gene_transcript"].map(parse)
    obs["gene"] = [g for g, _, _ in parsed]
    obs["tag"] = [t for _, t, _ in parsed]
    obs["ensg"] = [e for _, _, e in parsed]
    meta = pd.read_parquet(META)
    meta = meta[~meta["is_double"]]
    gears = {t[0] for t in meta["targets"]}
    obs["in_gears"] = obs["gene"].isin(gears)
    control = obs["gene_transcript"].str.contains("non-targeting", case=False)
    out = {
        "rows": len(obs), "columns": list(obs.columns), "controls": int(control.sum()),
        "tags": obs.loc[~control, "tag"].value_counts().to_dict(),
        "genes": int(obs.loc[~control, "gene"].nunique()),
        "genes_with_several_rows": int((obs.loc[~control, "gene"].value_counts() > 1).sum()),
        "gears_genes": len(gears),
        "gears_genes_found": int(len(gears & set(obs["gene"]))),
        "gears_genes_missing": sorted(gears - set(obs["gene"]))[:30],
    }  # fmt: skip
    g = obs[~control].copy()
    # per gene: the row GEARS most plausibly used (primary transcript first)
    g["primary"] = g["tag"].str.contains("P1")
    out["gears_rows_by_tag"] = g.loc[g["in_gears"], "tag"].value_counts().to_dict()
    out["gears_genes_with_several_rows"] = int((g.loc[g["in_gears"], "gene"].value_counts() > 1).sum())  # fmt: skip
    truth_gene = g.groupby("gene")["in_gears"].first()
    agg = g.sort_values("primary", ascending=False).groupby("gene").first()
    p = agg["energy_test_p_value"].to_numpy(float)
    q_all = bh(obs["energy_test_p_value"].to_numpy(float))
    obs["q_all"] = q_all
    agg["q_all"] = (
        obs[~control]
        .sort_values("tag")
        .groupby("gene")["q_all"]
        .min()
        .reindex(agg.index)
    )
    t = truth_gene.reindex(agg.index).to_numpy(bool)
    cells = agg["num_cells_filtered"].to_numpy(float)
    ad_n = agg["anderson_darling_counts"].to_numpy(float)
    kd = agg["fold_expr"].to_numpy(float)
    desc = {}
    for name, col in [
        ("energy_p", p),
        ("ad_counts", ad_n),
        ("cells", cells),
        ("fold_expr", kd),
    ]:
        desc[name] = {
            lab: [round(float(v), 4) for v in np.nanquantile(col[m], [0, 0.05, 0.25, 0.5, 0.75, 0.95, 1])]
            for lab, m in (("gears", t), ("not_gears", ~t))
        }  # fmt: skip
    out["per_gene_quantiles_0_5_25_50_75_95_100"] = desc
    rules = {
        "cells>=25": cells >= 25, "cells>=30": cells >= 30,
        "energy_p<0.05": p < 0.05, "energy_p<0.01": p < 0.01, "energy_p<0.001": p < 0.001,
        "energy_bh<0.05": agg["q_all"].to_numpy(float) < 0.05,
        "ad>10": ad_n > 10, "ad>=50": ad_n >= 50,
        "kd>=30%": kd <= 0.7,
        "ad>=50&cells>=25&kd>=30%": (ad_n >= 50) & (cells >= 25) & (kd <= 0.7),
        "energy_bh<0.05&cells>=25": (agg["q_all"].to_numpy(float) < 0.05) & (cells >= 25),
    }  # fmt: skip
    out["rules_vs_gears"] = {k: confusion(v, t) for k, v in rules.items()}
    # GEARS's own list before its 30-cell filter (obs categories only)
    cond = ad.read_h5ad(GEARS, backed="r").obs["condition"].astype(str).unique()
    gears_all = {
        c.split("+")[0] for c in cond if c != "ctrl" and "ctrl" in c.split("+")
    }
    out["gears_all_conditions"] = len(gears_all)
    g["measured"] = np.isfinite(g["fold_expr"]) & (g["control_expr"] > 0)
    out["rows_knockdown_not_measured"] = int((~g["measured"]).sum())
    row_ok = (
        (g["anderson_darling_counts"] >= 50)
        & (g["num_cells_filtered"] >= 25)
        & (~g["measured"] | (g["fold_expr"] <= 0.7))
    )
    g["row_ok"] = row_ok
    truth_all = np.array([x in gears_all for x in agg.index])
    variants = {
        "strong_any_row": g.groupby("gene")["row_ok"]
        .any()
        .reindex(agg.index)
        .to_numpy(bool),
        "strong_primary_row": g[g["primary"] | ~g["tag"].str.startswith("P")]
        .groupby("gene")["row_ok"]
        .any()
        .reindex(agg.index)
        .fillna(False)
        .to_numpy(bool),
        "strong_all_rows": g.groupby("gene")["row_ok"]
        .all()
        .reindex(agg.index)
        .to_numpy(bool),
    }
    # the form that is used (screens.strong): strict inequalities, knockdown measured
    import screens

    exact = pd.Series(screens.strong(g), index=g.index).groupby(g["gene"]).any()
    variants["strict_measured"] = exact.reindex(agg.index).to_numpy(bool)
    out["strong_vs_gears_all"] = {
        k: confusion(v, truth_all) for k, v in variants.items()
    }
    out["strict_measured_rows_per_gene_max"] = int(
        pd.Series(screens.strong(g)).groupby(g["gene"].to_numpy()).sum().max()
    )
    best = variants["strong_any_row"]
    cols = ["tag", "num_cells_filtered", "anderson_darling_counts", "fold_expr", "control_expr", "energy_test_p_value"]  # fmt: skip
    diff = {}
    for lab, m in (("rule_only", best & ~truth_all), ("gears_only", ~best & truth_all)):
        genes = list(agg.index[m])
        diff[lab] = (
            g[g["gene"].isin(genes)][["gene", *cols]].round(4).to_dict("records")
        )
    out["strong_any_row_differences"] = diff
    OUT.write_text(json.dumps(out, indent=1, default=str) + "\n")
    print(json.dumps(out, indent=1, default=str))


if __name__ == "__main__":
    main()
