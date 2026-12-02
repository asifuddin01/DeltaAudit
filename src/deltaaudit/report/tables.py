"""Markdown tables for the write-up, built only from results/summary."""

import pandas as pd

ORDER = ["B0", "B1", "B2", "B2-GO", "B3", "B4", "M1", "M2", "M3", "M3b"]
NAMES = {
    "B0": "B0 no change", "B1": "B1 train mean", "B2": "B2 ridge-linear", "B2-GO": "B2-GO linear + GO",
    "B3": "B3 kNN-GO", "B4": "B4 additive", "M1": "M1 MLP, no prior", "M2": "M2 GNN + GO",
    "M3": "M3 GNN + shuffled GO", "M3b": "M3b GNN + rewired GO",
}  # fmt: skip
SMALL = ("mse", "mse20")


def md(header: list[str], rows: list[list[str]]) -> str:
    lines = ["| " + " | ".join(header) + " |", "|" + "---|" * len(header)]
    esc = lambda r: " | ".join(x.replace("|", "\\|") for x in r)  # noqa: E731
    return "\n".join(lines + [f"| {esc(r)} |" for r in rows])


def p_text(p: float) -> str:
    return f"{p:.2g}"


def models(mt: pd.DataFrame, dataset: str, set_name: str, metrics: list[str]) -> str:
    """Mean [CI] per model and metric (pooled folds, seed-averaged)."""
    s = mt[
        (mt.dataset == dataset) & (mt.analysis_set == set_name) & (mt.fold == "pooled")
    ]
    cell = {(r.model, r.metric): r for r in s.itertuples()}
    rows = []
    for m in (m for m in ORDER if m in set(s.model)):
        out = [NAMES[m]]
        for k in metrics:
            r, d = cell[(m, k)], 4 if k in SMALL else 3
            out.append(f"{r.mean:.{d}f} [{r.ci_lo:.{d}f}, {r.ci_hi:.{d}f}]")
        rows.append(out)
    return md(["Model", *metrics], rows)


def comparisons(c: pd.DataFrame, dataset: str, set_name: str) -> str:
    s = c[(c.dataset == dataset) & (c.analysis_set == set_name) & (c.stratum == "")]
    rows = [
        [r.id, f"{r.a} vs {r.b}", r.metric, str(r.n), f"{r.obs:+.3f} [{r.ci_lo:+.3f}, {r.ci_hi:+.3f}]",
         p_text(r.p_raw), p_text(r.p_holm), p_text(r.p_wilcoxon), f"{r.median_d:+.3f}", f"{r.frac_pos:.2f}"]
        for r in s.itertuples()
    ]  # fmt: skip
    head = ["#", "Comparison", "Metric", "n", "mean d [CI]", "p", "p Holm", "p Wilcoxon", "median d", "share d > 0"]  # fmt: skip
    return md(head, rows)


def not_applicable(rung: dict, model: str) -> bool:
    """A model cannot beat itself, and some rungs test only certain models."""
    if "applies_to" in rung and model not in rung["applies_to"]:
        return True
    return any(v["model"] == model for v in rung.get("vs", []))


def ladder(lad: pd.DataFrame, rungs: list[dict]) -> str:
    rows = []
    for r in (
        lad.set_index("model")
        .loc[[m for m in ORDER if m in set(lad.model)]]
        .itertuples()
    ):
        marks = [
            (
                "n/a"
                if not_applicable(g, r.Index)
                else "yes" if getattr(r, g["id"]) else "no"
            )
            for g in rungs
        ]
        rows.append([NAMES[r.Index], *marks, f"{r.highest_rung} {r.highest_rung_name}"])
    return md(["Model", *[g["id"] for g in rungs], "Highest rung (continuous)"], rows)


def rung_key(rungs: list[dict]) -> str:
    return "; ".join(f"{g['id']} {g['name']}" for g in rungs)


def sensitivity(df: pd.DataFrame, labels: dict[str, str]) -> str:
    """Verdict string per analysis, with the reference verdict where it differs."""
    rows = []
    s = df[df.ref != "none"]
    for (an, ds, st), g in s.groupby(
        ["analysis", "dataset", "analysis_set"], sort=False
    ):
        cells = [f"{r.verdict}" if r.verdict == r.ref_verdict else f"**{r.verdict}** (was {r.ref_verdict})"
                 for r in g.itertuples()]  # fmt: skip
        rows.append([labels[an], ds, st, f"{g.n.min()}", *cells])
    return md(
        ["Analysis", "Dataset", "Set", "n", "C1", "C2", "C3", "C4", "C5", "C6"], rows
    )


def go_strata(df: pd.DataFrame, dataset: str) -> str:
    rows = [
        [f"{r.neighbours_min}" if r.neighbours_min == r.neighbours_max else f"{r.neighbours_min} to {r.neighbours_max}",
         str(r.n), f"{r.obs:+.3f} [{r.ci_lo:+.3f}, {r.ci_hi:+.3f}]", f"{r.frac_pos:.2f}"]
        for r in df[df.dataset == dataset].itertuples()
    ]  # fmt: skip
    return md(["GO neighbours in train+val", "n", "mean d [CI]", "share d > 0"], rows)


def longcap(df: pd.DataFrame, dataset: str, set_name: str) -> str:
    """Exploratory higher-cap comparisons on one dataset and set."""
    rows = [
        [r.id, f"{r.a} vs {r.b}", r.metric, str(r.n), f"{r.obs:+.3f} [{r.ci_lo:+.3f}, {r.ci_hi:+.3f}]",
         f"[{r.cluster_ci_lo:+.3f}, {r.cluster_ci_hi:+.3f}]", p_text(r.p_holm), r.verdict]
        for r in df[(df.dataset == dataset) & (df.analysis_set == set_name)].itertuples()
    ]  # fmt: skip
    head = [
        "#",
        "Comparison",
        "Metric",
        "n",
        "mean d [CI]",
        "cluster CI",
        "p Holm",
        "Verdict",
    ]
    return md(head, rows)
