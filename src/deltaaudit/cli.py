"""deltaaudit command-line interface. Commands are added phase by phase (BUILD_GUIDE Part H)."""

import platform
import time
from pathlib import Path

import typer
import yaml

from deltaaudit import __version__
from deltaaudit.manifest import pick_device

app = typer.Typer(
    no_args_is_help=True, help="DeltaAudit: audit of unseen-perturbation prediction."
)
ROOT = Path.cwd()  # Makefile and CI run from the repo root
DATASET_DIR = Path("configs/datasets")


def load_configs(names: list[str] | None, all_: bool) -> list[dict]:
    if all_:
        paths = sorted((ROOT / DATASET_DIR).glob("*.yaml"))
    elif names:
        paths = [ROOT / DATASET_DIR / f"{n}.yaml" for n in names]
    else:
        raise typer.BadParameter("give dataset names or --all")
    return [yaml.safe_load(p.read_text()) for p in paths]


def _yaml(name: str) -> dict:
    return yaml.safe_load((ROOT / "configs" / f"{name}.yaml").read_text())


def _gaf_path() -> str:
    src = yaml.safe_load((ROOT / DATASET_DIR / "go.yaml").read_text())
    a = src["assets"][0]
    return f"data/raw/{src['name']}/{a['id']}/{a['filename']}"


def _glob(*patterns: str) -> list[str]:
    """Repo-relative files matching the patterns, sorted (manifest inputs)."""
    return sorted(
        {p.relative_to(ROOT).as_posix() for g in patterns for p in ROOT.glob(g)}
    )


def _write_manifest(step: str, config: dict, inputs: list[str], t0: float) -> None:
    """Manifest of a whole-project step. Kept out of results/summary, which must stay
    byte-reproducible (a manifest holds wall time and the git SHA)."""
    import json

    from deltaaudit.manifest import build_manifest

    out = ROOT / "results" / "manifests" / f"{step}.json"
    out.parent.mkdir(parents=True, exist_ok=True)
    out.write_text(
        json.dumps(build_manifest(ROOT, config, inputs, t0), indent=2) + "\n"
    )


@app.command()
def info() -> None:
    """Print version, Python and the compute device that would be used."""
    typer.echo(
        f"deltaaudit {__version__} | python {platform.python_version()} | device {pick_device()}"
    )


@app.command()
def download(
    names: list[str] = typer.Argument(None, help="Dataset config names."),
    all_: bool = typer.Option(False, "--all", help="Every config in configs/datasets."),
) -> None:
    """Download, extract and pin raw assets into data/raw/<dataset>/<asset>/."""
    from deltaaudit.io.download import fetch_asset, render_sources

    configs = load_configs(names, all_)
    for cfg in configs:
        for asset in cfg["assets"]:
            res = fetch_asset(ROOT, cfg["name"], asset)
            typer.echo(f"{cfg['name']}/{asset['id']}: {res['status']}")
    every = load_configs(None, True)
    typer.echo(f"wrote {render_sources(ROOT, every).relative_to(ROOT)}")


@app.command()
def verify(
    skip_raw: bool = typer.Option(
        False, help="Skip raw-file checksums (CI and Colab have no data/raw)."
    ),
) -> None:
    """Checksums of every pinned raw file + leakage assertions on every split file."""
    from deltaaudit.data.leakage import verify_split_files
    from deltaaudit.io.checksums import read_pins
    from deltaaudit.io.checksums import verify as verify_pins

    problems = [] if skip_raw else verify_pins(ROOT)
    problems += verify_split_files(ROOT)
    for p in problems:
        typer.echo(p, err=True)
    if problems:
        typer.echo(f"verify FAILED: {len(problems)} problem(s)", err=True)
        raise typer.Exit(1)
    n_splits = len(list((ROOT / "data" / "splits").rglob("fold_*.json")))
    raw = "skipped" if skip_raw else f"{len(read_pins(ROOT))} pinned file(s) ok"
    typer.echo(f"verify ok: raw {raw}; {n_splits} split file(s) leak-free")


@app.command()
def card(
    names: list[str] = typer.Argument(None, help="Dataset config names."),
    all_: bool = typer.Option(False, "--all", help="Every config that has an h5ad."),
) -> None:
    """Write data/cards/<dataset>.{md,json}: cells, perturbations, genes, controls, knockdown."""
    import json

    from deltaaudit.data.card import render_card, scan_h5ad, summarize
    from deltaaudit.manifest import build_manifest

    out_dir = ROOT / "data" / "cards"
    out_dir.mkdir(parents=True, exist_ok=True)
    for cfg in (c for c in load_configs(names, all_) if "h5ad" in c):
        t0 = time.time()
        per, facts = scan_h5ad(
            str(ROOT / cfg["h5ad"]),
            cfg["preprocess"]["chunk_cells"],
            cfg["qc"]["knockdown_pseudocount"],
        )
        summary = summarize(per, facts, cfg["qc"]["min_cells"])
        summary["manifest"] = build_manifest(ROOT, cfg, [cfg["h5ad"]], t0)
        (out_dir / f"{cfg['name']}.json").write_text(
            json.dumps(summary, indent=2) + "\n"
        )
        (out_dir / f"{cfg['name']}.md").write_text(render_card(cfg, summary))
        gb = summary["manifest"]["peak_rss_bytes"] / 1e9
        typer.echo(f"{cfg['name']}: card written; peak RSS {gb:.2f} GB")


PROCESSED = Path("data/processed")
SUMMARY = Path("results/summary")


@app.command()
def preprocess(
    names: list[str] = typer.Argument(None, help="Dataset config names."),
    all_: bool = typer.Option(False, "--all", help="Every config that has an h5ad."),
    force: bool = typer.Option(
        False, help="Rebuild even if MANIFEST.json is up to date."
    ),
) -> None:
    """Pseudobulk (+ half-splits, delta, meta, genes, ctrl_embed) into data/processed/<dataset>/."""
    from deltaaudit.data.pseudobulk import preprocess as run
    from deltaaudit.manifest import up_to_date

    for cfg in (c for c in load_configs(names, all_) if "h5ad" in c):
        out = ROOT / PROCESSED / cfg["name"]
        if not force and up_to_date(out / "MANIFEST.json", ROOT, cfg, [cfg["h5ad"]]):
            typer.echo(f"{cfg['name']}: up to date, skipped")
            continue
        res = run(ROOT, cfg, out)
        m, q = res["manifest"], res["qc"]
        typer.echo(
            f"{cfg['name']}: kept {q['n_kept']}/{q['n_conditions_total']} perturbations "
            f"({len(q['dropped'])} dropped, n_cells < {q['min_cells']}); "
            f"{m['wall_time_s']:.0f} s, peak RSS {m['peak_rss_bytes'] / 1e9:.2f} GB"
        )


@app.command()
def describe(
    names: list[str] = typer.Argument(None, help="Dataset config names."),
    all_: bool = typer.Option(False, "--all", help="Every config that has an h5ad."),
) -> None:
    """sys_cos and split-half ceilings on all perturbations (descriptive; no model, no split)."""
    import json

    import pandas as pd

    from deltaaudit.data.card import QUANTILES
    from deltaaudit.eval.ceilings import describe as run
    from deltaaudit.eval.ceilings import summarize

    t0 = time.time()
    (ROOT / SUMMARY).mkdir(parents=True, exist_ok=True)
    for cfg in (c for c in load_configs(names, all_) if "h5ad" in c):
        d = ROOT / PROCESSED / cfg["name"]
        names_ = ("delta", "pb_half_A", "pb_half_B", "meta", "genes")
        desc = run(*(pd.read_parquet(d / f"{n}.parquet") for n in names_))
        desc.to_parquet(d / "descriptive.parquet")
        summary = {"dataset": cfg["name"], **summarize(desc, QUANTILES)}
        out = ROOT / SUMMARY / f"{cfg['name']}_descriptive.json"
        out.write_text(json.dumps(summary, indent=2) + "\n")
        typer.echo(
            f"{cfg['name']}: median sys_cos {summary['sys_cos']['q50']:.3f}, "
            f"median ceil_raw {summary['ceil_raw']['q50']:.3f}, "
            f"median ceil_pspec {summary['ceil_pspec']['q50']:.3f}"
        )
    done = [c["name"] for c in load_configs(names, all_) if "h5ad" in c]
    _write_manifest(
        "describe",
        {"datasets": done},
        _glob(*(f"{PROCESSED}/{n}/*.parquet" for n in done)),
        t0,
    )


@app.command("go-graph")
def go_graph_cmd(
    names: list[str] = typer.Argument(None, help="Dataset config names."),
    all_: bool = typer.Option(False, "--all", help="Every config that has an h5ad."),
    force: bool = typer.Option(
        False, help="Rebuild even if MANIFEST.json is up to date."
    ),
) -> None:
    """GO Jaccard kNN graphs (targets -> go/, panel+targets -> go_union/ with the M3b rewire) and coverage."""
    import json

    import pandas as pd
    import scipy.sparse as sp

    from deltaaudit.data import go_graph
    from deltaaudit.manifest import build_manifest, up_to_date

    models_cfg = yaml.safe_load((ROOT / "configs" / "models.yaml").read_text())
    go_cfg, m3b = models_cfg["go_graph"], models_cfg["learned"]["M3b"]
    src = yaml.safe_load((ROOT / DATASET_DIR / "go.yaml").read_text())
    if src["release"] != go_cfg["release"]:
        raise typer.BadParameter(
            f"models.yaml GO release {go_cfg['release']} != go.yaml {src['release']}"
        )
    asset = src["assets"][0]
    gaf = f"data/raw/{src['name']}/{asset['id']}/{asset['filename']}"
    (ROOT / SUMMARY).mkdir(parents=True, exist_ok=True)
    for cfg in (c for c in load_configs(names, all_) if "h5ad" in c):
        d = PROCESSED / cfg["name"]
        meta = pd.read_parquet(ROOT / d / "meta.parquet")
        genes = pd.read_parquet(ROOT / d / "genes.parquet")
        graphs = {
            "targets": (go_graph.GO_DIR, go_graph.target_nodes(meta), go_cfg),
            "union": (go_graph.GO_UNION_DIR, go_graph.union_nodes(meta, genes), {**go_cfg, "M3b": m3b}),
        }  # fmt: skip
        summary_path = ROOT / SUMMARY / f"{cfg['name']}_go_coverage.json"
        old = json.loads(summary_path.read_text()) if summary_path.exists() else {}
        summary = {"dataset": cfg["name"], **{k: old[k] for k in graphs if k in old}}
        for key, (sub, nodes, conf) in graphs.items():
            out = ROOT / d / sub
            inputs = [gaf, f"{d}/meta.parquet", f"{d}/genes.parquet"]
            if not force and up_to_date(out / "MANIFEST.json", ROOT, conf, inputs):
                typer.echo(f"{cfg['name']}/{key}: GO graph up to date, skipped")
                continue
            t0 = time.time()
            cov = go_graph.build(nodes, ROOT / gaf, go_cfg, out)
            if key == "union":
                nodes_, adj = go_graph.load(ROOT / d, sub)
                rw = go_graph.rewire(adj, m3b["nswap_per_edge"], m3b["seed"])
                sp.save_npz(out / "rewired.npz", rw)
            m = build_manifest(ROOT, conf, inputs, t0)
            (out / "MANIFEST.json").write_text(json.dumps(m, indent=2) + "\n")
            summary[key] = cov
            typer.echo(
                f"{cfg['name']}/{key}: {cov['n_with_edge']}/{cov['n_nodes']} nodes have a GO edge "
                f"({cov['n_annotated']} annotated, {cov['n_via_synonym']} via synonym), "
                f"{cov['n_edges']} edges, {time.time() - t0:.0f} s"
            )
        summary_path.write_text(json.dumps(summary, indent=2) + "\n")


@app.command()
def report() -> None:
    """Figures, reports/writeup.md, reports/site_post.md and the README results block, all from
    results/summary/ (plus the processed descriptive tables for Fig 1)."""
    from deltaaudit.report.figures import all_figures
    from deltaaudit.report.render import OUTPUTS, render_all

    t0 = time.time()
    for f in all_figures(ROOT):
        typer.echo(f"wrote {f.relative_to(ROOT)}")
    for name, text in render_all(ROOT).items():
        (ROOT / OUTPUTS[name]).write_text(text)
        typer.echo(f"wrote {OUTPUTS[name]}")
    _write_manifest("report", {}, _glob(f"{SUMMARY}/*", "reports/*_template.md"), t0)


@app.command()
def split(
    names: list[str] = typer.Argument(None, help="Dataset config names."),
    all_: bool = typer.Option(
        False, "--all", help="Every config with a splits section."
    ),
) -> None:
    """Write data/splits/<dataset>/fold_k.json (+ doubles split, summary.json) from meta."""
    import json

    import pandas as pd

    from deltaaudit.data.leakage import check_folds, check_split
    from deltaaudit.data.splits import (
        seen_2of2_split,
        split_summary,
        unseen_single_splits,
    )

    t0 = time.time()
    for cfg in (c for c in load_configs(names, all_) if "splits" in c):
        meta = pd.read_parquet(ROOT / PROCESSED / cfg["name"] / "meta.parquet")
        folds = unseen_single_splits(meta, cfg["splits"], cfg["name"])
        extra = (
            [seen_2of2_split(meta, cfg["name"])]
            if cfg["splits"].get("doubles_seen_2of2")
            else []
        )
        problems = check_folds(folds, meta) + [
            p for s in folds + extra for p in check_split(s, meta)
        ]
        if problems:
            raise typer.BadParameter("; ".join(problems))
        out = ROOT / "data" / "splits" / cfg["name"]
        out.mkdir(parents=True, exist_ok=True)
        for s in folds:
            (out / f"fold_{s['fold']}.json").write_text(json.dumps(s, indent=1) + "\n")
        for s in extra:
            (out / "doubles_seen_2of2.json").write_text(json.dumps(s, indent=1) + "\n")
        summary = split_summary(folds + extra, meta)
        (out / "summary.json").write_text(json.dumps(summary, indent=2) + "\n")
        typer.echo(
            f"{cfg['name']}: {len(folds)} folds + {len(extra)} extra split(s) written"
        )
    used = {c["name"]: c["splits"] for c in load_configs(names, all_) if "splits" in c}
    _write_manifest("split", used, [f"{PROCESSED}/{n}/meta.parquet" for n in used], t0)


@app.command()
def baselines(
    names: list[str] = typer.Argument(None, help="Dataset config names."),
    all_: bool = typer.Option(
        False, "--all", help="Every config with a splits section."
    ),
) -> None:
    """Fit/score the baselines on every split -> results/<dataset>/<model>/..., results/summary/baselines.csv."""
    import pandas as pd

    from deltaaudit.data.leakage import require_prereg, verify_split_files
    from deltaaudit.models.baselines import run_baselines
    from deltaaudit.pipeline import load_dataset, load_splits, summarize

    require_prereg(ROOT)
    if problems := verify_split_files(ROOT):
        raise typer.BadParameter("; ".join(problems))
    eval_cfg = yaml.safe_load((ROOT / "configs" / "eval.yaml").read_text())
    models_cfg = yaml.safe_load((ROOT / "configs" / "models.yaml").read_text())
    if not names and not all_:
        all_ = True
    frames = []
    for cfg in (c for c in load_configs(names, all_) if "splits" in c):
        data, splits = load_dataset(ROOT, cfg["name"]), load_splits(ROOT, cfg["name"])
        frames.append(
            run_baselines(ROOT, data, splits, eval_cfg, models_cfg, typer.echo)
        )
    table = summarize(pd.concat(frames), eval_cfg["metrics"], eval_cfg["statistics"])
    (ROOT / SUMMARY).mkdir(parents=True, exist_ok=True)
    table.to_csv(ROOT / SUMMARY / "baselines.csv", index=False, float_format="%.6g")
    typer.echo(f"wrote {SUMMARY}/baselines.csv ({len(table)} rows)")


@app.command()
def train(
    names: list[str] = typer.Argument(None, help="Dataset config names."),
    all_: bool = typer.Option(
        False, "--all", help="Every config with a splits section."
    ),
    models: str = typer.Option("M1,M2,M3,M3b", help="Comma-separated learned models."),
    folds: str = typer.Option("", help="Comma-separated folds (default: all)."),
    seeds: str = typer.Option(
        "", help="Comma-separated seeds (default: eval.yaml learned_seeds)."
    ),
    device: str = typer.Option(
        "auto", help="auto (cuda > mps > cpu), cuda, mps or cpu."
    ),
    smoke: bool = typer.Option(
        False, help="Fold 0, seed 0, every model; time it and project the grid."
    ),
) -> None:
    """Train/score learned models (resumable) -> results/<ds>/<model>/<run>/fold_k/; timing + summary."""
    import json

    import pandas as pd

    from deltaaudit.data.leakage import require_prereg, verify_split_files
    from deltaaudit.manifest import pick_device
    from deltaaudit.models.train import run_learned, runs
    from deltaaudit.pipeline import (
        RESULTS,
        load_dataset,
        load_splits,
        split_tag,
        summarize,
    )

    require_prereg(ROOT)
    if problems := verify_split_files(ROOT):
        raise typer.BadParameter("; ".join(problems))
    eval_cfg = yaml.safe_load((ROOT / "configs" / "eval.yaml").read_text())
    cfg = yaml.safe_load((ROOT / "configs" / "models.yaml").read_text())["learned"]
    dev = pick_device() if device == "auto" else device
    model_list = models.split(",")
    seed_list = (
        [0]
        if smoke
        else [int(s) for s in seeds.split(",")] if seeds else eval_cfg["learned_seeds"]
    )
    fold_list = [0] if smoke else [int(f) for f in folds.split(",")] if folds else None
    if not names and not all_:
        all_ = True
    frames, timing = [], {"device": dev, "datasets": {}}
    for c in (c for c in load_configs(names, all_) if "splits" in c):
        data = load_dataset(ROOT, c["name"])
        splits = [
            s for s in load_splits(ROOT, c["name"])
            if s["split_type"] == "unseen_single" and (fold_list is None or s["fold"] in fold_list)
        ]  # fmt: skip
        frames.append(
            run_learned(
                ROOT,
                data,
                splits,
                eval_cfg,
                cfg,
                model_list,
                seed_list,
                dev,
                typer.echo,
            )
        )
        if smoke:
            n_folds, n_seeds = c["splits"]["n_folds"], len(eval_cfg["learned_seeds"])
            per_model = {}
            for m in model_list:
                secs = [
                    json.loads((ROOT / RESULTS / c["name"] / m / r / split_tag(splits[0]) / "MANIFEST.json").read_text())["wall_time_s"]
                    for r, _, _ in runs(m, cfg, eval_cfg, [0])
                ]  # fmt: skip
                per_model[m] = {
                    "s_per_run": sum(secs) / len(secs),
                    "n_runs_full_grid": len(secs) * n_folds * n_seeds,
                }
            total = sum(
                v["s_per_run"] * v["n_runs_full_grid"] for v in per_model.values()
            )
            timing["datasets"][c["name"]] = {
                "models": per_model,
                "projected_full_grid_h": total / 3600,
            }
    scores = pd.concat(frames, ignore_index=True)
    (ROOT / SUMMARY).mkdir(parents=True, exist_ok=True)
    if smoke:
        timing["projected_full_grid_h"] = sum(
            d["projected_full_grid_h"] for d in timing["datasets"].values()
        )
        (ROOT / SUMMARY / "train_timing.json").write_text(
            json.dumps(timing, indent=2) + "\n"
        )
        typer.echo(
            f"projected full grid on {dev}: {timing['projected_full_grid_h']:.2f} h"
        )
        return
    table = summarize(scores, eval_cfg["metrics"], eval_cfg["statistics"])
    table.to_csv(
        ROOT / SUMMARY / "learned_by_run.csv", index=False, float_format="%.6g"
    )
    typer.echo(f"wrote {SUMMARY}/learned_by_run.csv ({len(table)} rows)")


def _phase8_configs() -> tuple[dict, dict]:
    from deltaaudit.data.leakage import require_prereg, verify_split_files

    require_prereg(ROOT)
    if problems := verify_split_files(ROOT):
        raise typer.BadParameter("; ".join(problems))

    def load(n: str) -> dict:
        return yaml.safe_load((ROOT / "configs" / f"{n}.yaml").read_text())

    return load("eval"), load("secondary")


@app.command()
def evaluate(
    names: list[str] = typer.Argument(None, help="Dataset config names."),
    all_: bool = typer.Option(
        False, "--all", help="Every config with a splits section."
    ),
) -> None:
    """Seed-averaged per-perturbation scores + F2 diagnostics -> results/summary/{scores.csv, model_table.csv, diagnosis.json}."""
    import json

    from deltaaudit.eval.audit import run_evaluate
    from deltaaudit.report.facts import study_facts

    t0 = time.time()
    eval_cfg, sec_cfg = _phase8_configs()
    if not names and not all_:
        all_ = True
    ds = [c["name"] for c in load_configs(names, all_) if "splits" in c]
    out = run_evaluate(ROOT, ds, eval_cfg, sec_cfg)
    for n in ds:
        best = out["diagnosis"][n]["best_learned"]
        typer.echo(
            f"{n}: best learned by inner-val raw_r = {best['selected']} {best['val_raw_r']}"
        )
    typer.echo(
        f"wrote {SUMMARY}/scores.csv ({len(out['scores'])} rows), model_table.csv, diagnosis.json"
    )
    facts = study_facts(ROOT, ds)
    (ROOT / SUMMARY / "study.json").write_text(json.dumps(facts, indent=2) + "\n")
    inputs = _glob(*(f"results/{n}/*/**/scores.parquet" for n in ds))
    _write_manifest("evaluate", {"eval": eval_cfg, "secondary": sec_cfg}, inputs, t0)


@app.command()
def stats() -> None:
    """Paired bootstrap + Holm (C1-C6 and secondary), cluster bootstrap, decisions, ladder ->
    results/summary/{comparisons.csv, decisions.json, ladder.csv}. Run `evaluate` first.
    """
    from deltaaudit.eval.audit import run_stats

    t0 = time.time()
    eval_cfg, sec_cfg = _phase8_configs()
    go_cfg, gaf, rungs = (
        _yaml("models")["go_graph"],
        _gaf_path(),
        _yaml("ladder")["rungs"],
    )
    out = run_stats(ROOT, eval_cfg, sec_cfg, rungs, ROOT / gaf, go_cfg)
    c = out["comparisons"]
    fam = c[(c.family == "primary") & (c.stratum == "")]
    for r in fam.itertuples():
        typer.echo(f"{r.id} {r.a} vs {r.b} ({r.metric}): d={r.obs:+.4f} "
                   f"[{r.ci_lo:+.4f}, {r.ci_hi:+.4f}] p={r.p_raw:.4g} p_holm={r.p_holm:.4g}")  # fmt: skip
    typer.echo(
        f"wrote {SUMMARY}/comparisons.csv ({len(c)} rows), decisions.json, ladder.csv"
    )
    conf = {"eval": eval_cfg, "secondary": sec_cfg, "ladder": rungs, "go": go_cfg}
    _write_manifest(
        "stats", conf, [gaf, f"{SUMMARY}/scores.csv", f"{SUMMARY}/diagnosis.json"], t0
    )


def _hvg_names(cfg: dict) -> dict[str, str]:
    return {v: f"{cfg['dataset']}__hvg_{v}" for v in ("all", "train")}


@app.command("hvg-panels")
def hvg_panels_cmd(
    device: str = typer.Option(
        "auto", help="auto (cuda > mps > cpu), cuda, mps or cpu."
    ),
) -> None:
    """Phase 9: re-select the gene panel from all cells vs control + train cells (one fold),
    build both derived datasets and fit every single-perturbation model on that fold."""
    from deltaaudit.eval.sensitivity import fit_fold, hvg_panels
    from deltaaudit.manifest import up_to_date
    from deltaaudit.pipeline import load_splits

    t0 = time.time()
    eval_cfg, sec_cfg = _phase8_configs()
    cfg, models_cfg, gaf = (
        sec_cfg["sensitivity"]["hvg_reselection"],
        _yaml("models"),
        _gaf_path(),
    )
    ds_cfg, base = load_configs([cfg["dataset"]], False)[0], cfg["dataset"]
    conf = {"hvg": cfg, "models": models_cfg, "eval": eval_cfg, "dataset": ds_cfg}
    inputs = [
        gaf,
        ds_cfg["h5ad"],
        *_glob(f"{PROCESSED}/{base}/*.parquet", f"data/splits/{base}/fold_*.json"),
    ]
    built = all(
        (ROOT / PROCESSED / n / "delta.parquet").exists()
        for n in _hvg_names(cfg).values()
    )
    if built and up_to_date(
        ROOT / "results/manifests/hvg-panels.json", ROOT, conf, inputs
    ):
        typer.echo("hvg-panels: up to date, skipped")
        return
    names = hvg_panels(ROOT, ds_cfg, cfg, load_splits(ROOT, base),
                       models_cfg["go_graph"], models_cfg["learned"]["M3b"], ROOT / gaf)  # fmt: skip
    assert names == _hvg_names(cfg)
    dev, seeds = pick_device() if device == "auto" else device, eval_cfg[
        "learned_seeds"
    ]
    for n in names.values():
        fit_fold(ROOT, n, eval_cfg, models_cfg, cfg["fold"], seeds, dev, typer.echo)
    _write_manifest("hvg-panels", conf, inputs, t0)
    typer.echo(f"built and fitted {', '.join(names.values())} (fold {cfg['fold']})")


@app.command()
def sensitivity() -> None:
    """Phase 9 sensitivity analyses -> results/summary/{sensitivity.csv, sensitivity.md}.
    Run `evaluate`, `stats` and `hvg-panels` first."""
    from deltaaudit.eval.sensitivity import run_sensitivity

    t0 = time.time()
    eval_cfg, sec_cfg = _phase8_configs()
    names = _hvg_names(sec_cfg["sensitivity"]["hvg_reselection"])
    if not all(
        (ROOT / "data/processed" / n / "delta.parquet").exists() for n in names.values()
    ):
        raise typer.BadParameter(
            "HVG panels missing: run `deltaaudit hvg-panels` first"
        )
    run_sensitivity(ROOT, eval_cfg, sec_cfg, names)
    inputs = [
        f"{SUMMARY}/{f}" for f in ("scores.csv", "comparisons.csv", "diagnosis.json")
    ]
    inputs += _glob(*(f"results/{n}/*/**/scores.parquet" for n in names.values()))
    _write_manifest("sensitivity", {"eval": eval_cfg, "secondary": sec_cfg}, inputs, t0)
    typer.echo((ROOT / SUMMARY / "sensitivity.md").read_text())


@app.command()
def longcap(
    device: str = typer.Option(
        "auto", help="auto (cuda > mps > cpu), cuda, mps or cpu."
    ),
    smoke: bool = typer.Option(
        False, help="Fold 0, seed 0, every model; time it and project the grid."
    ),
) -> None:
    """Exploratory: learned models with a higher epoch cap -> results/summary/{longcap.csv, longcap.json}."""
    from deltaaudit.eval.exploratory import fit_longcap, run_longcap

    t0 = time.time()
    eval_cfg, _ = _phase8_configs()
    cfg, learned = _yaml("exploratory")["longcap"], _yaml("models")["learned"]
    dev = pick_device() if device == "auto" else device
    seeds, folds = ([0], [0]) if smoke else (eval_cfg["learned_seeds"], None)
    for name in cfg["datasets"]:
        fit_longcap(
            ROOT, name, eval_cfg, learned, cfg, seeds, dev, folds=folds, log=typer.echo
        )
    if smoke:
        n_folds = next(c for c in load_configs(None, True) if "splits" in c)["splits"][
            "n_folds"
        ]
        hours = (time.time() - t0) * n_folds * len(eval_cfg["learned_seeds"]) / 3600
        typer.echo(f"projected full grid on {dev}: {hours:.2f} h")
        return
    out = run_longcap(
        ROOT, eval_cfg, learned, cfg, ROOT / _gaf_path(), _yaml("models")["go_graph"]
    )
    inputs = [f"{SUMMARY}/scores.csv"]
    inputs += _glob(
        *(f"results/{n}__longcap/*/**/scores.parquet" for n in cfg["datasets"])
    )
    _write_manifest(
        "longcap", {"longcap": cfg, "learned": learned, "eval": eval_cfg}, inputs, t0
    )
    for r in out["comparisons"].itertuples():
        typer.echo(f"{r.dataset} {r.analysis_set} {r.id} {r.a} vs {r.b} ({r.metric}): d={r.obs:+.4f} "
                   f"[{r.ci_lo:+.4f}, {r.ci_hi:+.4f}] p_holm={r.p_holm:.3g}")  # fmt: skip
