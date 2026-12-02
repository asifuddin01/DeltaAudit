"""results/summary/study.json: every design fact the write-up quotes, read from configs, cards,
QC reports, split summaries and training manifests (CLAUDE.md rule 4)."""

import json
from pathlib import Path

import yaml


def study_facts(root: Path, names: list[str]) -> dict:
    load = lambda p: json.loads((root / p).read_text())  # noqa: E731
    cfg = {n: yaml.safe_load((root / f"configs/{n}.yaml").read_text())
           for n in ("eval", "models", "secondary")}  # fmt: skip
    learned, st = cfg["models"]["learned"], cfg["eval"]["statistics"]
    out: dict = {
        "n_bootstrap": st["bootstrap_B"], "bootstrap_seed": st["bootstrap_seed"],
        "alpha": st["alpha"], "ci_pct": round(100 * st["ci"]),
        "n_seeds": len(cfg["eval"]["learned_seeds"]),
        "n_permutations": len(cfg["eval"]["shuffle_permutations"]),
        "n_family": len(cfg["eval"]["family"]), "top_k_genes": cfg["eval"]["top_k_genes"],
        "h1_margin": cfg["eval"]["decision_rules"]["H1"]["equivalence_margin"],
        "h1_rho": cfg["eval"]["decision_rules"]["H1"]["spearman_threshold"],
        "h2_fraction": cfg["eval"]["decision_rules"]["H2"]["far_below_ceiling_fraction"],
        "go": cfg["models"]["go_graph"], "cluster_cut": cfg["eval"]["cluster_bootstrap"]["cut_height"],
        "max_epochs": learned["max_epochs"], "hidden": learned["mlp"]["hidden"],
        "hops": learned["sgc"]["hops"], "hvg": cfg["secondary"]["sensitivity"]["hvg_reselection"],
        "datasets": {}, "n_learned_runs": 0,
    }  # fmt: skip
    for n in names:
        card, qc = load(f"data/cards/{n}.json"), load(f"data/processed/{n}/qc.json")
        splits = load(f"data/splits/{n}/summary.json")
        folds = [v for k, v in splits.items() if k.startswith("unseen_single")]
        ep: dict = {}
        for p in sorted((root / "results" / n).glob("M*/**/MANIFEST.json")):
            info = json.loads(p.read_text())["fit_info"]
            e = ep.setdefault(p.relative_to(root / "results" / n).parts[0], [])
            e.append(info["epochs_run"] >= learned["max_epochs"])
        out["n_learned_runs"] += sum(map(len, ep.values()))
        out["datasets"][n] = {
            **{k: card[k] for k in ("n_cells", "n_genes", "n_ctrl_cells", "n_single", "n_double")},
            "n_kept": qc["n_kept"], "n_dropped": len(qc["dropped"]), "min_cells": qc["min_cells"],
            "n_folds": len(folds), "n_train": folds[0]["n_train"], "n_val": folds[0]["n_val"],
            "n_test_min": min(f["n_test"] for f in folds),
            "n_in_panel": sum(f["n_test_target_in_panel"] for f in folds),
            "n_out_of_panel": sum(f["n_test"] - f["n_test_target_in_panel"] for f in folds),
            "runs_at_epoch_cap": {m: {"n": sum(v), "of": len(v)} for m, v in ep.items()},
        }  # fmt: skip
    return out
