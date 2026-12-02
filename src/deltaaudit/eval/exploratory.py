"""Exploratory, post-hoc (DECISIONS 2026-12-02): the learned models with a higher epoch cap.

The registered grid is left alone. The higher-cap runs use the same data, splits, seeds and early
stopping, but live under results/<dataset>__longcap/, so no registered summary can pick them up.
"""

import json
from pathlib import Path

import numpy as np
import pandas as pd

from deltaaudit.data.leakage import SPLITS_DIR
from deltaaudit.eval.audit import (
    SINGLE,
    SUMMARY,
    cluster_labels,
    collect,
    compare,
    seed_average,
)
from deltaaudit.eval.sensitivity import verdict
from deltaaudit.pipeline import RESULTS, load_dataset, load_splits, split_tag

SUFFIX = "__longcap"
LONG = "-long"  # model-name suffix in the comparison table


def longcap_data(root: Path, name: str) -> tuple[dict, list[dict]]:
    """The registered dataset and single-perturbation splits under the derived name. The split
    files are copied (gitignored), so `verify` checks them and manifests hash them."""
    data = load_dataset(root, name)
    splits = [s for s in load_splits(root, name) if s["split_type"] == SINGLE]
    data["name"] = name + SUFFIX
    d = root / SPLITS_DIR / data["name"]
    d.mkdir(parents=True, exist_ok=True)
    for s in splits:
        (d / f"{split_tag(s)}.json").write_text(json.dumps(s, indent=1) + "\n")
    return data, splits


def fit_longcap(
    root: Path, name: str, eval_cfg: dict, learned: dict, cfg: dict, seeds: list[int],
    device: str, models: list[str] | None = None, folds: list[int] | None = None, log=print,
) -> pd.DataFrame:  # fmt: skip
    from deltaaudit.models.train import run_learned

    data, splits = longcap_data(root, name)
    splits = [s for s in splits if folds is None or s["fold"] in folds]
    conf = {**learned, "max_epochs": cfg["max_epochs"]}
    return run_learned(
        root, data, splits, eval_cfg, conf, models or cfg["models"], seeds, device, log
    )


def training_facts(root: Path, name: str, max_epochs: int) -> dict:
    """Per model: runs, runs stopped by the cap, epochs, inner-validation pspec_r."""
    out: dict = {}
    for p in sorted((root / RESULTS / name).glob("M*/**/MANIFEST.json")):
        info = json.loads(p.read_text())["fit_info"]
        out.setdefault(p.relative_to(root / RESULTS / name).parts[0], []).append(info)
    return {
        m: {
            "n_runs": len(v),
            "n_at_cap": sum(i["epochs_run"] >= max_epochs for i in v),
            "best_epoch_median": float(np.median([i["best_epoch"] for i in v])),
            "best_epoch_max": max(i["best_epoch"] for i in v),
            "val_pspec_r_mean": float(np.mean([i["best_val_pspec_r"] for i in v])),
        }
        for m, v in out.items()
    }


def run_longcap(
    root: Path, eval_cfg: dict, learned: dict, cfg: dict, gaf: Path, go_cfg: dict
) -> dict:
    """-> results/summary/{longcap.csv, longcap.json}. Needs `evaluate` and the higher-cap runs."""
    out = root / SUMMARY
    main = pd.read_csv(out / "scores.csv")
    stats, alpha = eval_cfg["statistics"], eval_cfg["statistics"]["alpha"]
    comps = [{"id": f"E{i + 1}", "a": a, "b": b, "metric": m}
             for i, (m, (a, b)) in enumerate((m, p) for m in cfg["metrics"] for p in cfg["pairs"])]  # fmt: skip
    rows, facts = [], {"max_epochs": cfg["max_epochs"], "registered_max_epochs": learned["max_epochs"], "datasets": {}}  # fmt: skip
    for ds in cfg["datasets"]:
        long = seed_average(collect(root, ds + SUFFIX), eval_cfg["metrics"])
        long = long.assign(dataset=ds, model=long.model + LONG)
        pp = pd.concat([main[main.dataset == ds], long], ignore_index=True)
        pp = pp[pp.split_type == SINGLE]
        cut = eval_cfg["cluster_bootstrap"]["cut_height"]
        clusters = cluster_labels(root, load_dataset(root, ds), gaf, go_cfg, cut)
        means = {}
        for st in cfg["analysis_sets"]:
            s = pp[pp.analysis_set == st]
            rows += compare(
                s, comps, {"dataset": ds, "analysis_set": st}, stats, clusters
            )
            means[st] = {
                m: g[cfg["metrics"]].mean().to_dict() for m, g in s.groupby("model")
            }
        w = pp[pp.analysis_set == "all"].pivot(
            index="condition", columns="model", values="pspec_r"
        )
        facts["datasets"][ds] = {
            "training": training_facts(root, ds + SUFFIX, cfg["max_epochs"]),
            "registered": training_facts(root, ds, learned["max_epochs"]),
            "mean": means,
            # A model that never met the old cap must be unchanged by a higher one.
            "max_abs_change_pspec_r": {m: float((w[m + LONG] - w[m]).abs().max()) for m in cfg["models"]},
        }  # fmt: skip
    df = pd.DataFrame(rows)
    df["verdict"] = [
        verdict(o, p, alpha) for o, p in zip(df.obs, df.p_holm, strict=True)
    ]
    df.to_csv(out / "longcap.csv", index=False, float_format="%.6g")
    (out / "longcap.json").write_text(json.dumps(facts, indent=2) + "\n")
    return {"comparisons": df, "facts": facts}
