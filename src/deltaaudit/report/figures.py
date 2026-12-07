"""All figures, and only here (CLAUDE.md style rule). Static PNGs for the write-up.

Colors: reference data-viz palette, light mode (categorical slots 1-2 are a validated pair).
"""

import json
import shutil
from pathlib import Path

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt  # noqa: E402
import numpy as np  # noqa: E402
import pandas as pd  # noqa: E402
import yaml  # noqa: E402

from deltaaudit.report.tables import NAMES, ORDER, not_applicable  # noqa: E402

SURFACE = "#fcfcfb"
TEXT = "#0b0b0b"
TEXT_2 = "#52514e"
GRID = "#e4e3df"
MUTED = "#b5b4ae"
SERIES = ["#2a78d6", "#eb6834"]
DPI = 200


def _style(ax) -> None:
    ax.set_facecolor(SURFACE)
    for side in ("top", "right"):
        ax.spines[side].set_visible(False)
    for side in ("left", "bottom"):
        ax.spines[side].set_color(GRID)
    ax.tick_params(colors=TEXT_2, labelsize=8, length=0)
    ax.grid(axis="y", color=GRID, linewidth=0.6)
    ax.set_axisbelow(True)
    ax.xaxis.label.set_color(TEXT_2)
    ax.yaxis.label.set_color(TEXT_2)
    ax.xaxis.label.set_size(9)
    ax.yaxis.label.set_size(9)


def _ecdf(x: np.ndarray) -> tuple[np.ndarray, np.ndarray]:
    x = np.sort(x[~np.isnan(x)])
    return x, np.arange(1, len(x) + 1) / len(x)


def fig_sys_variation(desc: pd.DataFrame, title: str, out: Path) -> Path:
    """Fig 1: (A) sys_cos histogram with median; (B) split-half ceiling ECDFs, raw vs pspec."""
    fig, (a, b) = plt.subplots(1, 2, figsize=(9, 3.4), facecolor=SURFACE)
    sys_cos = desc["sys_cos"].dropna()
    a.hist(sys_cos, bins=40, color=SERIES[0], edgecolor=SURFACE, linewidth=1)
    med = float(sys_cos.median())
    a.axvline(med, color=TEXT_2, linewidth=1, linestyle="--")
    a.annotate(f"median {med:.2f}", (med, 0.97), xycoords=("data", "axes fraction"),
               xytext=(4, 0), textcoords="offset points", ha="left", va="top",
               fontsize=8, color=TEXT)  # fmt: skip
    a.set_xlabel("cos(Δ_p, mean Δ)  — systematic variation")
    a.set_ylabel("perturbations")
    a.set_title(
        "A  Similarity to the average effect", loc="left", fontsize=9, color=TEXT
    )

    for col, color, label in (
        ("ceil_raw", SERIES[0], "raw Pearson Δ"),
        ("ceil_pspec", SERIES[1], "perturbation-specific"),
    ):
        x, y = _ecdf(desc[col].to_numpy())
        m = float(np.median(x))
        b.plot(x, y, color=color, linewidth=2, label=f"{label} (median {m:.2f})")
        b.plot(
            [m], [0.5], marker="o", markersize=5, color=color, markeredgecolor=SURFACE
        )
    b.set_xlabel("split-half Pearson r  (noise ceiling)")
    b.set_ylabel("fraction of perturbations ≤ r")
    b.set_ylim(0, 1.02)
    b.set_title("B  Noise ceiling (dots: medians)", loc="left", fontsize=9, color=TEXT)
    leg = b.legend(frameon=False, fontsize=8, loc="upper left")
    for t in leg.get_texts():
        t.set_color(TEXT)

    for ax in (a, b):
        _style(ax)
    fig.suptitle(f"{title}  (n = {len(desc):,} perturbations; target gene excluded)",
                 x=0.01, ha="left", fontsize=10, color=TEXT)  # fmt: skip
    fig.tight_layout()
    out.parent.mkdir(parents=True, exist_ok=True)
    fig.savefig(out, dpi=DPI, facecolor=SURFACE)
    plt.close(fig)
    return out


def _save(fig, out: Path) -> Path:
    fig.tight_layout()
    out.parent.mkdir(parents=True, exist_ok=True)
    fig.savefig(out, dpi=DPI, facecolor=SURFACE)
    plt.close(fig)
    return out


def _title(ax, text: str) -> None:
    ax.set_title(text, loc="left", fontsize=10, color=TEXT)


def _legend(ax, **kw) -> None:
    for t in ax.legend(frameon=False, fontsize=8, **kw).get_texts():
        t.set_color(TEXT)


def _horizontal(ax, labels: list[str]) -> None:
    """Row labels on y, light vertical grid, first row on top."""
    _style(ax)
    ax.grid(axis="y", visible=False)
    ax.grid(axis="x", color=GRID, linewidth=0.6)
    ax.set_yticks(range(len(labels)), labels, color=TEXT, fontsize=8)
    ax.set_ylim(len(labels) - 0.5, -0.5)
    ax.spines["left"].set_visible(False)


def fig_headline(
    mt: pd.DataFrame, ceiling: float, dataset: str, set_name: str, out: Path
) -> Path:
    """Fig 2: raw_r -> pspec_r per model, mean and CI."""
    s = mt[
        (mt.dataset == dataset) & (mt.analysis_set == set_name) & (mt.fold == "pooled")
    ]
    models = [m for m in ORDER if m in set(s.model)]
    fig, ax = plt.subplots(figsize=(7.5, 4.2), facecolor=SURFACE)
    cell = {(r.model, r.metric): r for r in s.itertuples()}
    for i, m in enumerate(models):
        raw, spec = cell[(m, "raw_r")], cell[(m, "pspec_r")]
        ax.plot([raw.mean, spec.mean], [i, i], color=MUTED, linewidth=1.5, zorder=1)
        for r, c in ((raw, SERIES[0]), (spec, SERIES[1])):
            ax.plot(
                [r.ci_lo, r.ci_hi], [i, i], color=c, linewidth=3.5, alpha=0.35, zorder=2
            )
            ax.plot(
                r.mean, i, "o", color=c, markersize=8, markeredgecolor=SURFACE, zorder=3
            )
    for c, lab in zip(
        SERIES, ("raw_r (headline)", "pspec_r (perturbation-specific)"), strict=True
    ):
        ax.plot([], [], "o", color=c, markersize=7, label=lab)
    ax.axvline(
        ceiling,
        color=TEXT_2,
        linewidth=1,
        linestyle="--",
        label="split-half ceiling, pspec_r (conservative)",
    )
    _horizontal(ax, [NAMES[m] for m in models])
    ax.set_xlabel("mean Pearson r over held-out perturbations (bars: 95% CI)")
    _title(
        ax, f"Headline metric vs perturbation-specific metric ({dataset}, {set_name})"
    )
    _legend(
        ax,
        loc="upper center",
        bbox_to_anchor=(0.4, -0.14),
        ncol=3,
        columnspacing=1,
        handletextpad=0.4,
    )
    return _save(fig, out)


def fig_diagnosed_failure(
    scores: pd.DataFrame, diag: dict, dataset: str, set_name: str, out: Path
) -> Path:
    """Fig 3: B1's per-perturbation raw_r vs sys_cos, with the F2 example marked."""
    s = scores[
        (scores.dataset == dataset)
        & (scores.analysis_set == set_name)
        & (scores.model == "B1")
    ]
    fig, ax = plt.subplots(figsize=(5.4, 4.4), facecolor=SURFACE)
    ax.scatter(
        s.sys_cos,
        s.raw_r,
        s=18,
        color=SERIES[0],
        alpha=0.55,
        edgecolor=SURFACE,
        linewidth=0.4,
    )
    rho = diag["spearman_B1_raw_r_vs_sys_cos"]
    ax.annotate(f"Spearman ρ = {rho['rho']:.3f}, n = {rho['n']}\nB1's pspec_r is 0 for every point",
                (0.03, 0.97), xycoords="axes fraction", va="top", fontsize=8, color=TEXT)  # fmt: skip
    if ex := diag["example"]:
        x, y = ex["sys_cos"], ex["B1_raw_r"]
        ax.plot(x, y, "o", color=SERIES[1], markersize=8, markeredgecolor=SURFACE)
        text = f"{ex['condition']}: {ex['model']} raw_r {ex['raw_r']:.2f}, pspec_r {ex['pspec_r']:.3f}"
        ax.annotate(text, (x, y), xytext=(0.98, 0.06), textcoords="axes fraction", ha="right", fontsize=8, color=TEXT,
                    arrowprops={"arrowstyle": "-", "color": TEXT_2, "linewidth": 0.8})  # fmt: skip
    _style(ax)
    ax.grid(axis="x", color=GRID, linewidth=0.6)
    ax.set_xlabel("sys_cos: cos(Δ of the perturbation, mean Δ)")
    ax.set_ylabel("raw_r of the train-mean baseline (B1)")
    _title(ax, f"B1's score = similarity to the mean ({dataset})")
    return _save(fig, out)


def fig_forest(c: pd.DataFrame, dataset: str, set_name: str, out: Path) -> Path:
    """Fig 4: pre-registered comparisons, bootstrap and cluster-bootstrap CIs, Holm p."""
    s = c[
        (c.dataset == dataset) & (c.analysis_set == set_name) & (c.stratum == "")
    ].reset_index()
    fig, ax = plt.subplots(figsize=(7.8, 3.6), facecolor=SURFACE)
    for i, r in s.iterrows():
        ax.plot(
            [r.ci_lo, r.ci_hi],
            [i - 0.1] * 2,
            color=SERIES[0],
            linewidth=2.5,
            solid_capstyle="round",
        )
        ax.plot(
            r.obs, i - 0.1, "o", color=SERIES[0], markersize=8, markeredgecolor=SURFACE
        )
        ax.plot(
            [r.cluster_ci_lo, r.cluster_ci_hi],
            [i + 0.2] * 2,
            color=MUTED,
            linewidth=2,
            solid_capstyle="round",
        )
        ax.annotate(
            f"p Holm = {r.p_holm:.2g}",
            (1.01, i),
            xycoords=("axes fraction", "data"),
            va="center",
            fontsize=8,
            color=TEXT,
        )
    ax.plot([], [], "-o", color=SERIES[0], label="perturbation bootstrap")
    ax.plot([], [], "-", color=MUTED, linewidth=2, label="GO-cluster bootstrap")
    ax.axvline(0, color=TEXT_2, linewidth=1)
    _horizontal(ax, [f"{r.id}  {r.a} − {r.b}  ({r.metric})" for r in s.itertuples()])
    ax.set_xlabel("mean paired difference, 95% CI")
    _title(ax, f"Pre-registered comparisons ({dataset}, {set_name}, n = {s.n.iloc[0]})")
    _legend(ax, loc="upper center", bbox_to_anchor=(0.5, -0.17), ncol=2)
    return _save(fig, out)


def fig_prior(
    scores: pd.DataFrame, strata: pd.DataFrame, dataset: str, out: Path
) -> Path:
    """Fig 5 (exploratory): per-perturbation M2 - M3 by GO neighbours; mean and CI per stratum."""
    s = scores[
        (scores.dataset == dataset)
        & (scores.analysis_set == "all")
        & (scores.split_type == "unseen_single")
    ]
    w = s.pivot(index="condition", columns="model", values="pspec_r")
    d = (w["M2"] - w["M3"]).dropna()
    n = (
        s.drop_duplicates("condition")
        .set_index("condition")
        .n_go_neighbours.loc[d.index]
    )
    fig, ax = plt.subplots(figsize=(7, 4), facecolor=SURFACE)
    rng = np.random.default_rng(0)  # horizontal jitter only
    labels = []
    for i, r in enumerate(strata[strata.dataset == dataset].itertuples()):
        x = d[(n >= r.neighbours_min) & (n <= r.neighbours_max)]
        ax.scatter(
            i + rng.uniform(-0.25, 0.25, len(x)),
            x,
            s=9,
            color=SERIES[0],
            alpha=0.3,
            linewidth=0,
        )
        ax.errorbar(
            i,
            r.obs,
            [[r.obs - r.ci_lo], [r.ci_hi - r.obs]],
            color=SERIES[1],
            linewidth=2,
            capsize=7,
            capthick=2,
        )
        ax.plot(i, r.obs, "o", color=SERIES[1], markersize=4)
        rng_text = (
            f"{r.neighbours_min}"
            if r.neighbours_min == r.neighbours_max
            else f"{r.neighbours_min}–{r.neighbours_max}"
        )
        labels.append(f"{rng_text}\nn = {r.n}")
    ax.plot(
        [], [], "o", color=SERIES[0], alpha=0.5, markersize=4, label="one perturbation"
    )
    ax.plot([], [], "-o", color=SERIES[1], label="mean, 95% CI")
    ax.axhline(0, color=TEXT_2, linewidth=1)
    _style(ax)
    ax.set_xticks(range(len(labels)), labels)
    ax.set_xlabel("GO neighbours of the target among training perturbations")
    ax.set_ylabel("pspec_r difference, M2 − M3")
    _title(
        ax,
        f"Does GO content help where GO coverage is higher? ({dataset}, exploratory)",
    )
    _legend(ax, loc="upper center", bbox_to_anchor=(0.5, -0.22), ncol=2)
    return _save(fig, out)


def fig_ladder(lad: pd.DataFrame, rungs: list[dict], out: Path) -> Path:
    """Fig 6: rungs cleared per model; dark = part of the continuous run from the bottom."""
    lad = lad.set_index("model").loc[[m for m in ORDER if m in set(lad.model)]]
    ids = [g["id"] for g in rungs]
    fig, ax = plt.subplots(figsize=(8.6, 3.9), facecolor=SURFACE)
    for i, r in enumerate(lad.itertuples()):
        top = ids.index(r.highest_rung)
        for j, g in enumerate(rungs):
            ok, na = getattr(r, g["id"]), not_applicable(g, r.Index)
            face = SERIES[0] if j <= top else "#c9ddf4" if ok else "#f0efeb"
            ax.add_patch(
                plt.Rectangle((j - 0.46, i - 0.42), 0.92, 0.84, facecolor=face)
            )
            text = "n/a" if na else "✓" if ok else "✗"
            ax.text(
                j,
                i,
                text,
                ha="center",
                va="center",
                fontsize=9,
                color="white" if j <= top else TEXT_2,
            )
    _horizontal(ax, [NAMES[m] for m in lad.index])
    ax.grid(visible=False)
    ax.set_xlim(-0.5, len(ids) - 0.5)
    ax.set_xticks(
        range(len(ids)),
        [f"{g['id']}\n{g['name'].replace(' ', chr(10), 1)}" for g in rungs],
        fontsize=7,
    )
    ax.spines["bottom"].set_visible(False)
    _title(
        ax,
        f"Validation ladder ({lad.dataset.iloc[0]}; dark = cleared continuously from L0)",
    )
    return _save(fig, out)


def all_figures(root: Path) -> list[Path]:
    """Every figure for the write-up, from results/summary (Fig 1 also needs the processed table)."""
    summary, figs = root / "results/summary", root / "reports/figures"
    read = lambda n: pd.read_csv(summary / f"{n}.csv")  # noqa: E731

    def cfg(n: str) -> dict:
        return yaml.safe_load((root / f"configs/{n}.yaml").read_text())

    primary, set_name = (
        cfg("eval")["primary_dataset"],
        cfg("eval")["analysis_sets"]["primary"],
    )
    replication = cfg("secondary")["replication_dataset"]
    scores, mt, strata = read("scores"), read("model_table"), read("go_strata")
    comps = read("comparisons").fillna({"stratum": ""})
    diag = json.loads((summary / "diagnosis.json").read_text())
    out = []
    for ds in (primary, replication):
        desc = root / "data/processed" / ds / "descriptive.parquet"
        if desc.exists():
            out.append(
                fig_sys_variation(
                    pd.read_parquet(desc), ds, figs / f"fig1_sys_variation_{ds}.png"
                )
            )
        d = diag[ds][set_name]
        out += [
            fig_headline(mt, d["mean_ceil_pspec"], ds, set_name, figs / f"fig2_headline_{ds}.png"),
            fig_diagnosed_failure(scores, d, ds, set_name, figs / f"fig3_diagnosed_failure_{ds}.png"),
            fig_forest(comps, ds, set_name, figs / f"fig4_forest_{ds}.png"),
            fig_prior(scores, strata, ds, figs / f"fig5_prior_{ds}.png"),
        ]  # fmt: skip
    out.append(
        fig_ladder(read("ladder"), cfg("ladder")["rungs"], figs / "fig6_ladder.png")
    )
    return out + page_images(root, primary)


PAGE_NAMES = {
    "B0": "No change", "B1": "Average effect", "B2": "Ridge-linear", "B2-GO": "Ridge-linear + GO",
    "B3": "GO-neighbour average", "M1": "Network, no graph", "M2": "Network + GO",
    "M3": "Network + shuffled GO", "M3b": "Network + rewired GO",
}  # fmt: skip
PAGE_FIGURES = ("fig2_headline", "fig3_diagnosed_failure", "fig4_forest", "fig5_prior")


def page_images(root: Path, dataset: str) -> list[Path]:
    """Copies of the figures the project page uses, beside the page so the folder is portable."""
    out = root / "reports/project_page/images"
    out.mkdir(parents=True, exist_ok=True)
    names = [f"{f}_{dataset}.png" for f in PAGE_FIGURES] + ["fig6_ladder.png"]
    return [Path(shutil.copy(root / "reports/figures" / n, out / n)) for n in names]


def html_headline(mt: pd.DataFrame, ceiling: float, dataset: str, set_name: str) -> str:
    """Fig 2 as HTML rows (readable on a phone and in dark mode): raw_r and pspec_r per model."""
    s = mt[
        (mt.dataset == dataset) & (mt.analysis_set == set_name) & (mt.fold == "pooled")
    ]
    cell = {(r.model, r.metric): r for r in s.itertuples()}
    used = [r for (_, k), r in cell.items() if k in ("raw_r", "pspec_r")]
    top = np.ceil(10 * max(r.ci_hi for r in used)) / 10
    pct = lambda v: f"{100 * max(v, 0.0) / top:.2f}%"  # noqa: E731
    ceil = f'<i class="ceil" style="left:{pct(ceiling)}"></i>'
    rows = []
    for m in (m for m in ORDER if (m, "raw_r") in cell):
        raw, spec = cell[(m, "raw_r")], cell[(m, "pspec_r")]
        lo, hi = sorted((raw.mean, spec.mean))
        bands = "".join(
            f'<i class="ci {c}" style="left:{pct(r.ci_lo)};width:{pct(r.ci_hi - max(r.ci_lo, 0))}"></i>'
            for r, c in ((raw, "r"), (spec, "s"))
        )
        dots = "".join(
            f'<i class="dot {c}" style="left:{pct(r.mean)}"></i>'
            for r, c in ((raw, "r"), (spec, "s"))
        )
        rows.append(
            f'<div class="row"><span class="name">{PAGE_NAMES[m]}</span><span class="track" aria-hidden="true">{ceil}{bands}'
            f'<i class="bar" style="left:{pct(lo)};width:{pct(hi - lo)}"></i>{dots}</span>'
            f'<span class="num">{raw.mean:.3f} → {spec.mean:.3f}</span></div>'
        )
    ticks = "".join(
        f'<span style="left:{pct(t)}">{t:.1f}</span>'
        for t in np.arange(0, top + 0.05, 0.1)
    )
    key = (
        '<div class="key"><span><i class="r"></i>usual score (raw_r)</span>'
        '<span><i class="s"></i>specific score (pspec_r)</span>'
        '<span><i class="c"></i>noise ceiling, specific score</span></div>'
    )
    axis = f'<div class="row axis" aria-hidden="true"><span class="name"></span><span class="track">{ticks}</span><span class="num"></span></div>'
    return "\n".join(['<div class="chart">', key, *rows, axis, "</div>"])
