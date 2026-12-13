"""Supplementary Figure 2. Cells and reliability of the knockdowns (G7), and the benefit against
reliability.

(a) Cells per knockdown of each screen's gene list (gate G9). (b) Reliability of each knockdown: the
pseudobulk estimate 1 - 1/(n v), and for HepG2 and Jurkat the Spearman-Brown corrected split-half
correlation, which checks it (G7 kept quartiles only). (c) Mean benefit of the scored knockdowns in
tenths of each screen's reliability.

  PYTHONPATH=src:paper/analysis .venv/bin/python -m paper.figures.figS2_reliability
"""

import numpy as np
import pandas as pd
from matplotlib.lines import Line2D
from matplotlib.patches import Rectangle

from paper.figures import facts
from paper.figures.style import GENE, INK, INK2, PAGE_MM, PANEL, WHITE, Canvas

L, R = 4.0, PAGE_MM - 4.0
SCREENS = facts.SCREENS
GAP = 9.0
TENTHS = 10


def heading(cv, x, y, letter, s):
    cv.letter(x, y, letter)
    cv.text(x + 5.0, y + 0.45, s, size="title")


def data() -> dict:
    """Per screen: cells and pseudobulk reliability of every knockdown of the gene list, the scored mask
    and the benefit; checked against G7's medians and quartiles."""
    g7 = facts._json(facts.GATES / "G7.json")
    out = {}
    for s in SCREENS:
        lst = pd.read_csv(facts.GATES / f"G9_{s}.tsv", sep="\t")
        with np.load(facts.SECONDARY / f"from_primary_{s}.npz") as z:
            rel = z["reliability"]
        g = facts.per_gene(s)
        cells = lst["cells"].to_numpy(float)
        assert len(rel) == len(cells) == len(g["b_full"]), s
        assert np.median(cells) == g7[s]["median_cells"], s
        assert np.allclose(
            np.quantile(rel, [0.25, 0.5, 0.75]),
            g7[s]["reliability_from_pseudobulk"],
            atol=6e-4,
        ), s
        out[s] = {
            "cells": cells,
            "rel": rel,
            "scored": g["scored"],
            "b": g["b_full"],
            "split": g7[s].get("split_half"),
        }
    return out


def box(ax, y, v, fc=PANEL, ec=INK2, ls="-", whiskers=True, h=0.48):
    """Percentile box: 25th to 75th, median line; 5th to 95th whiskers when the values are all here."""
    p5, p25, p50, p75, p95 = (
        np.percentile(v, [5, 25, 50, 75, 95]) if whiskers else (None, *v, None)
    )
    if whiskers:
        ax.plot([p5, p95], [y, y], color=INK2, lw=0.7, zorder=2, solid_capstyle="butt")
    ax.add_patch(
        Rectangle((p25, y - h / 2), p75 - p25, h, fc=fc, ec=ec, lw=0.6, ls=ls, zorder=3)
    )
    ax.plot([p50, p50], [y - h / 2, y + h / 2], color=INK2, lw=0.9, zorder=4)
    return p50


def rows(ax, labels, styles):
    n = len(labels)
    ax.set_ylim(n - 0.4, -0.6)
    ax.set_yticks(range(n))
    ax.set_yticklabels(labels)
    for lab, st in zip(ax.get_yticklabels(), styles, strict=True):
        lab.set_color(INK2 if st == "sub" else INK)
        lab.set_fontsize(7 if st == "sub" else 8)
    ax.tick_params(axis="y", length=0)
    ax.spines["left"].set_visible(False)


def panel_a(cv, d, x0, w, y0) -> float:
    med = {s: float(np.median(d[s]["cells"])) for s in SCREENS}
    most = max(med, key=med.get)
    heading(cv, x0, y0, "a", f"{facts.SHORT[most]} has the most cells per knockdown")
    top, h = y0 + 10.5, 4 * 6.4
    ax = cv.axes("a_ax", x0 + 13.0, top, w - 14.0, h)
    lo = min(v["cells"].min() for v in d.values())
    hi = max(np.percentile(v["cells"], 95) for v in d.values())
    for k, s in enumerate(SCREENS):
        box(ax, k, d[s]["cells"])
    rows(ax, [facts.SHORT[s] for s in SCREENS], ["main"] * len(SCREENS))
    ax.set_xscale("log")
    ax.minorticks_off()
    ticks = [t for t in (30, 100, 300, 1000, 3000) if lo / 1.5 <= t <= hi * 1.5]
    ax.set_xticks(ticks)
    ax.set_xticklabels([str(t) if t < 1000 else f"{t // 1000}k" for t in ticks])
    ax.set_xlim(lo / 1.25, hi * 1.3)
    ax.set_xlabel("cells per knockdown")
    return top + h + 10.5


def panel_b(cv, d, x0, w, y0) -> float:
    both = [s for s in SCREENS if d[s]["split"] is not None]
    assert all(
        np.median(d[s]["rel"]) > d[s]["split"][1] for s in both
    ), "the title of panel b no longer holds"
    heading(cv, x0, y0, "b", "The pseudobulk estimate exceeds the split-half")
    labels, styles, k = [], [], 0
    top = y0 + 10.5
    n_rows = len(SCREENS) + len(both)
    h = n_rows * 5.0
    ax = cv.axes("b_ax", x0 + 15.0, top, w - 16.0, h)
    for s in SCREENS:
        box(ax, k, d[s]["rel"])
        labels.append(facts.SHORT[s])
        styles.append("main")
        k += 1
        if d[s]["split"] is not None:
            box(
                ax,
                k,
                d[s]["split"],
                fc=WHITE,
                ls=(0, (2.0, 1.2)),
                whiskers=False,
                h=0.40,
            )
            labels.append("split-half")
            styles.append("sub")
            k += 1
    rows(ax, labels, styles)
    ax.set_xlim(0, 1.0)
    ax.set_xticks([0, 0.25, 0.5, 0.75, 1.0])
    ax.set_xticklabels(["0", "0.25", "0.5", "0.75", "1"])
    ax.set_xlabel("reliability of the knockdown's response")
    return top + h + 10.5


def tenths(rel, b) -> tuple:
    """Median reliability and mean benefit in each tenth of a screen's reliability."""
    cuts = np.quantile(rel, np.linspace(0, 1, TENTHS + 1))
    idx = np.clip(np.searchsorted(cuts, rel, side="right") - 1, 0, TENTHS - 1)
    return (np.array([np.median(rel[idx == j]) for j in range(TENTHS)]),
            np.array([b[idx == j].mean() for j in range(TENTHS)]))  # fmt: skip


def panel_c(cv, d, x0, w, y0, h) -> float:
    curves = {
        s: tenths(d[s]["rel"][d[s]["scored"]], d[s]["b"][d[s]["scored"]])
        for s in SCREENS
    }
    higher = sum(m[-1] > m[0] for _, m in curves.values())
    heading(
        cv,
        x0,
        y0,
        "c",
        f"Benefit rises with reliability in {higher} of {len(SCREENS)} screens",
    )
    top = y0 + 10.5
    ax = cv.axes("c_ax", x0 + 13.0, top, w - 14.0, h)
    for s in SCREENS:
        x, m = curves[s]
        ax.plot(
            x,
            m,
            color=GENE,
            lw=0.9,
            marker=facts.MARKERS[s],
            ms=3.4,
            mfc=GENE,
            mec=WHITE,
            mew=0.3,
            zorder=3,
        )
    ys = np.concatenate([m for _, m in curves.values()])
    assert 0 < ys.min() and ys.max() < 0.7
    ax.set_xlim(0, 1.0)
    ax.set_xticks([0, 0.25, 0.5, 0.75, 1.0])
    ax.set_xticklabels(["0", "0.25", "0.5", "0.75", "1"])
    ax.set_ylim(0, 0.7)
    ax.set_yticks([0, 0.2, 0.4, 0.6])
    ax.set_yticklabels(["0", "0.2", "0.4", "0.6"])
    ax.set_xlabel("reliability (pseudobulk estimate), median of each tenth")
    ax.set_ylabel("mean benefit per gene")
    handles = [
        Line2D(
            [],
            [],
            color=GENE,
            lw=0.9,
            marker=facts.MARKERS[s],
            ms=3.4,
            mfc=GENE,
            mec=WHITE,
            mew=0.3,
        )
        for s in SCREENS
    ]
    ax.legend(handles, [facts.LABEL[s] for s in SCREENS], loc="upper left", fontsize=7, handlelength=2.4,
              borderaxespad=0.3, labelcolor=INK2)  # fmt: skip
    return top + h + 10.5


def draw() -> Canvas:
    import matplotlib.pyplot as plt

    d = data()
    w2 = (R - L - GAP) / 2

    def layout(cv) -> float:
        y0 = 3.0
        ya = panel_a(cv, d, L, w2, y0)
        yb = panel_b(cv, d, L, w2, ya + 4.0)
        # panel c beside a and b, its axis ending where b's does
        return max(yb, panel_c(cv, d, L + w2 + GAP, w2, y0, yb - y0 - 21.0))

    probe = Canvas(PAGE_MM, 300.0)
    h = layout(probe)
    plt.close(probe.fig)
    cv = Canvas(PAGE_MM, round(h + 2.0, 1))
    layout(cv)
    return cv


if __name__ == "__main__":
    import json

    from paper.figures.style import digest

    cv = draw()
    found = cv.check()
    paths = cv.save("figS2_reliability")
    print(
        json.dumps(
            {"size_mm": [cv.w, cv.h], "check": found, "files": digest(paths)},
            indent=1,
            ensure_ascii=False,
        )
    )
