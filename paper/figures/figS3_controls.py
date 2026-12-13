"""Supplementary Figure 3. The tests of the tests, on the discovery screen before step 1.

(a) PC1: theta_1's 95% interval on simulated responses whose share kept is known. (b) PC3: placebo
restrictions, in four runs, each after the amendment that the run before it called for. (c) PC8:
knowledge built from the outcome, planted in the amount that the real restriction removes, through the
registered decision rule (gate G8). (d) The decision rule's family-wise error in simulation. (e) PC5:
bias of the block placebos under the two controls, which decides the calibration.

  PYTHONPATH=src:paper/analysis .venv/bin/python -m paper.figures.figS3_controls
"""

from pathlib import Path

import numpy as np
from matplotlib.patches import Rectangle

from paper.figures import facts
from paper.figures.style import (
    DARK,
    FAINT,
    INK,
    INK2,
    MUTED,
    PAGE_MM,
    RQ,
    WHITE,
    Canvas,
)

L, R = 4.0, PAGE_MM - 4.0
GAP = 10.0
W2 = (R - L - GAP) / 2
CONTROLS = Path("paper/analysis/controls")
NOMINAL = 0.05  # level of the difference test of PC3 (pilot plan: "reject in about 5%")
BIAS_MAX = 0.10  # PC5, criterion (a) of Amendment 4: |mean placebo contrast| at most 10% of the margin
CONFIGS = ("new:1", "new:3", "new:10", "copied:3", "copied:10")


def ctl(name: str) -> dict:
    return facts._json(CONTROLS / f"{name}.json")


def heading(cv, x, y, letter, s):
    cv.letter(x, y, letter)
    cv.text(x + 5.0, y + 0.45, s, size="title")


def pct(v: float) -> str:
    return f"{100 * v:.0f}%"


def config_label(k: str) -> str:
    kind, n = k.split(":")
    return f"{n} {kind} term{'s' if n != '1' else ''} per gene"


# --- a: PC1 ---------------------------------------------------------------------------------------
def panel_a(cv, x0, w, y0) -> float:
    pc1 = ctl("PC1")
    mix = sorted(pc1["per_mixture"].values(), key=lambda v: v["true_retained_share"])
    share = np.array([v["true_retained_share"] for v in mix])
    h1 = np.array([100 * v["decisions"]["below"] for v in mix])
    riv = np.array([100 * v["decisions"]["above"] for v in mix])
    wrong = sum(v["decisions"]["above"] for v in mix if v["true_retained_share"] < 0.5) + sum(
        v["decisions"]["below"] for v in mix if v["true_retained_share"] > 0.5)  # fmt: skip
    assert wrong == 0, "the title of panel a no longer holds"
    cover = min(v["ci_coverage"] for v in mix)
    heading(
        cv, x0, y0, "a", "PC1: $\\theta_1$'s interval decides correctly or not at all"
    )
    top, h = y0 + 10.5, 34.0
    ax = cv.axes("a_ax", x0 + 13.0, top, w - 15.0, h)
    c = RQ[1]
    ax.axvline(0.5, color=INK2, lw=0.6, ls=(0, (2.0, 1.4)), zorder=1)
    ax.plot(share, h1, color=c["base"], lw=1.2, marker="o", ms=3.4, mec=WHITE, mew=0.3, zorder=3,
            label="H1: more than half lost")  # fmt: skip
    ax.plot(share, riv, color=c["text"], lw=1.2, ls=(0, (3.0, 1.6)), marker="s", ms=3.0, mec=WHITE, mew=0.3, zorder=3,
            label="rival: at least half kept")  # fmt: skip
    ax.text(0.5, 112, "one half", fontsize=7, color=INK2, ha="center", va="bottom")
    ax.legend(loc="center left", fontsize=7, handlelength=2.6, borderaxespad=0.2, labelcolor=INK2,
              title=f"decides ({pc1['n_reps']} runs each)", title_fontsize=7, alignment="left")  # fmt: skip
    ax.get_legend().get_title().set_color(INK2)
    ax.set_xlim(-0.06, 0.68)
    ax.set_xticks([0, 0.2, 0.4, 0.6])
    ax.set_xticklabels(["0", "0.2", "0.4", "0.6"])
    ax.set_ylim(-6, 106)
    ax.set_yticks([0, 50, 100])
    ax.set_xlabel("true share of the benefit kept")
    ax.set_ylabel("runs deciding (%)")
    end = cv.para(x0 + 13.0, top + h + 10.4, f"the interval covered the true contrast in at least {pct(cover)} of runs at every share",
                  w - 15.0, size="note", color=INK2)  # fmt: skip
    return end + 1.0


# --- b: PC3 ---------------------------------------------------------------------------------------
def panel_b(cv, x0, w, y0) -> float:
    runs = [ctl(n) for n in ("PC3_first_run", "PC3_second_run", "PC3_third_run", "PC3")]
    fd = {
        q: np.array([100 * r["per_case"][q]["difference_detected"] for r in runs])
        for q in ("RQ2", "RQ3")
    }
    assert all(
        r["per_case"][q]["concludes_equivalent"] == 1.0
        for r in runs
        for q in ("RQ2", "RQ3")
    )
    assert fd["RQ2"][0] > 2 * 100 * NOMINAL and all(
        (v[1:] <= 2 * 100 * NOMINAL).all() for v in fd.values()
    ), "title of b"
    heading(cv, x0, y0, "b", "PC3: false differences near 5% after widening")
    top, h = y0 + 10.5, 34.0
    ax = cv.axes("b_ax", x0 + 13.0, top, w - 15.0, h)
    x = np.arange(1, len(runs) + 1)
    for q, n, mk, ls in (("RQ2", 2, "o", "-"), ("RQ3", 3, "s", (0, (3.0, 1.6)))):
        ax.plot(
            x,
            fd[q],
            color=RQ[n]["base"],
            lw=1.2,
            ls=ls,
            marker=mk,
            ms=3.4,
            mec=WHITE,
            mew=0.3,
            zorder=3,
            label=q,
        )
    ax.axhline(100 * NOMINAL, color=INK2, lw=0.6, ls=(0, (1.2, 1.2)), zorder=1)
    ax.text(
        len(runs) + 0.42,
        100 * NOMINAL,
        "5%",
        fontsize=7,
        color=INK2,
        va="center",
        ha="left",
    )
    ax.legend(
        loc="upper right",
        fontsize=7,
        handlelength=2.6,
        borderaxespad=0.2,
        labelcolor=INK2,
    )
    ax.set_xlim(0.6, len(runs) + 0.4)
    ax.set_xticks(x)
    ax.set_xticklabels(
        ["1\nas planned", "2\nAmendment 2", "3\nAmendment 3", "4\nAmendment 4"],
        linespacing=1.1,
    )
    ax.set_ylim(-1, 16)
    ax.set_yticks([0, 5, 10, 15])
    ax.set_ylabel("false differences (%)")
    n_reps = runs[-1]["n_reps"]
    end = cv.para(x0 + 13.0, top + h + 10.4, f"placebos called equivalent in all {n_reps} runs of every case", w - 15.0, size="note",
                  color=INK2)  # fmt: skip
    return end + 1.0


# --- c: PC8 ---------------------------------------------------------------------------------------
def panel_c(cv, y0) -> float:
    pc8 = ctl("PC8")
    m, cases = pc8["margin"], pc8["per_case"]
    beyond = {
        q: [k for k in CONFIGS if cases[q]["per_config"][k]["beyond_margin"]]
        for q in ("RQ2", "RQ3")
    }
    assert beyond == {
        "RQ2": [],
        "RQ3": ["copied:3"],
    }, "the title of panel c no longer holds"
    assert cases["RQ3"]["meets_g8"] and not cases["RQ2"]["meets_g8"]
    heading(
        cv,
        L,
        y0,
        "c",
        "PC8, planted hindsight of the real size: only three copied terms per gene move RQ3 past the margin",
    )
    lab_w, ax_w, col_w, mid = 37.0, 45.0, 19.0, 9.0
    blocks = [L + lab_w, L + lab_w + ax_w + col_w + mid]
    head = y0 + 9.0
    notes = {"RQ2": "second dating: never past the margin, so it decides nothing",
             "RQ3": "past the margin with three copied terms per gene, called equivalent in no run: G8 met"}  # fmt: skip
    titles = {
        "RQ2": f"{RQ[2]['name']}, {cases['RQ2']['pairs']:,} pairs",
        "RQ3": f"{RQ[3]['name']}, {cases['RQ3']['pairs']:,} pairs",
    }
    bottoms = []
    for q, n, x in (("RQ2", 2, blocks[0]), ("RQ3", 3, blocks[1])):
        cv.rich(
            x,
            cv.baseline(head, "body"),
            [(q, RQ[n]["text"], "bold"), (f"  {titles[q]}", INK, "bold")],
            size="body",
            va="baseline",
        )
        bottoms.append(
            cv.para(
                x,
                head + 4.6,
                notes[q],
                ax_w + col_w,
                size="note",
                color=INK2,
                caps=True,
            )
        )
    top = max(bottoms) + 7.0
    pitch = 5.6
    k = len(CONFIGS)
    for i, cfg in enumerate(CONFIGS):
        cv.text(L + 1.0, top + pitch * (i + 0.5), config_label(cfg), va="center")
    lim = (-1.9, 0.7)
    rng = np.random.default_rng(7)
    for q, n, x in (("RQ2", 2, blocks[0]), ("RQ3", 3, blocks[1])):
        ax = cv.axes(f"c_{q}", x, top, ax_w, pitch * k)
        ax.add_patch(Rectangle((-1.0, -0.5), 2.0, k, fc=FAINT, ec="none", zorder=0))
        cv.text(
            x + ax_w + 3.0,
            top - 2.2,
            "called equivalent",
            size="note",
            color=INK2,
            va="bottom",
        )
        for i, cfg in enumerate(CONFIGS):
            v = cases[q]["per_config"][cfg]
            reps = np.array([r[0] for r in v["rows"]]) / m
            assert lim[0] < reps.min() and reps.max() < lim[1], (q, cfg)
            ax.plot(reps, i + rng.uniform(-0.2, 0.2, len(reps)), marker="o", ms=2.0, color=MUTED, mec=WHITE, mew=0.15, ls="none",
                    zorder=3)  # fmt: skip
            ax.plot(
                [reps.mean()],
                [i],
                marker="D",
                ms=4.2,
                color=RQ[n]["base"],
                mec=WHITE,
                mew=0.5,
                zorder=5,
            )
            inside = v["decision_t"]["inside"]
            cv.text(x + ax_w + 3.0, top + pitch * (i + 0.5), f"{pct(inside)} of {v['n_reps']}", size="note", va="center",
                    color=RQ[n]["text"] if v["meets_g8"] else INK2, weight="bold" if v["meets_g8"] else "normal")  # fmt: skip
        ax.axvline(0, color=INK2, lw=0.6, zorder=1)
        ax.axvline(-1, color=INK, lw=0.8, zorder=2)
        ax.text(-1, -0.75, "margin", fontsize=7, color=INK, ha="center", va="bottom")
        ax.set_ylim(k - 0.5, -0.5)
        ax.set_yticks([])
        ax.spines["left"].set_visible(False)
        ax.set_xlim(*lim)
        ax.set_xticks([-1.5, -1, -0.5, 0, 0.5])
        ax.set_xticklabels(["−1.5", "−1", "−0.5", "0", "0.5"])
        ax.set_xlabel("planted shift, in margins")
    return key_c(cv, L + 1.0, top + pitch * k + 13.0, pc8)


def key_c(cv, x, y, pc8) -> float:
    for kind, lab in (("dot", "one run"), ("mean", "mean of the runs"), ("band", "inside the margin, ±1"),
                      ("g8", f"bold: meets G8 (past the margin, equivalent in at most {pct(facts.gt.MAX_INSIDE)} of {pc8['n_full']} runs)")):  # fmt: skip
        if kind == "dot":
            cv.ax.plot(
                [x + 1.2], [y], marker="o", ms=2.0, color=MUTED, mec=WHITE, mew=0.15
            )
            cv.zone((x + 0.4, y - 0.8, x + 2.0, y + 0.8), "c_key_dot")
            tx = x + 3.2
        elif kind == "mean":
            for j, n in enumerate((2, 3)):
                cv.ax.plot(
                    [x + 1.2 + 2.4 * j],
                    [y],
                    marker="D",
                    ms=3.6,
                    color=RQ[n]["base"],
                    mec=WHITE,
                    mew=0.4,
                )
            cv.zone((x + 0.3, y - 1.0, x + 4.5, y + 1.0), "c_key_mean")
            tx = x + 5.6
        elif kind == "band":
            cv.box(
                "c_key_band",
                x,
                y - 1.3,
                6.0,
                2.6,
                fc=FAINT,
                ec="none",
                r=0.2,
                register=False,
            )
            cv.zone((x, y - 1.3, x + 6.0, y + 1.3), "c_key_band")
            tx = x + 7.6
        else:
            tx = x
        cv.text(tx, y, lab, size="note", color=INK2, va="center")
        x = tx + cv.width_of(lab, "note") + 6.0
    return y + 3.0


# --- d: the decision rule -------------------------------------------------------------------------
def panel_d(cv, x0, w, y0) -> float:
    dr = ctl("decision_rule")
    sc = sorted(dr["per_scale"], key=float)
    xs = np.array([float(s) for s in sc])
    fam = np.array([100 * dr["per_scale"][s]["family_level"]["family"] for s in sc])
    o95 = np.array([100 * dr["per_scale"][s]["95"]["family"] for s in sc])
    target = (
        100 * (1 - facts.settings()["level"]) * 4
    )  # four questions, simultaneous intervals (section 3.8)
    se = 100 * dr["mc_se_at_family_level"]
    assert (fam <= target + 3 * se).all() and (
        o95 > 2 * target
    ).all(), "the title of panel d no longer holds"
    heading(cv, x0, y0, "d", "The decision rule keeps the family error near 5%")
    top, h = y0 + 10.5, 32.0
    ax = cv.axes("d_ax", x0 + 13.0, top, w - 40.0, h)
    ax.plot(
        xs, fam, color=DARK, lw=1.3, marker="o", ms=3.4, mec=WHITE, mew=0.3, zorder=3
    )
    ax.plot(
        xs,
        o95,
        color=INK2,
        lw=1.1,
        ls=(0, (3.0, 1.6)),
        marker="s",
        ms=3.0,
        mec=WHITE,
        mew=0.3,
        zorder=3,
    )
    ax.axhline(target, color=INK2, lw=0.6, ls=(0, (1.2, 1.2)), zorder=1)
    ax.set_xscale("log", base=2)
    ax.set_xticks(xs)
    ax.set_xticklabels([f"{v:g}" for v in xs])
    ax.minorticks_off()
    ax.set_xlim(xs[0] / 1.35, xs[-1] * 1.35)
    ax.set_ylim(0, 22)
    ax.set_yticks([0, 5, 10, 15, 20])
    ax.set_xlabel("scale of standard errors")
    ax.set_ylabel("any wrong decision (%)")
    lx = x0 + 13.0 + (w - 40.0) + 3.0
    y_of = lambda v: top + h * (1 - v / 22)  # noqa: E731
    cv.text(
        lx,
        y_of(fam[-1]),
        "registered rule",
        size="note",
        color=DARK,
        weight="bold",
        va="center",
    )
    cv.text(
        lx,
        y_of(o95[-1]),
        "ordinary 95% intervals",
        size="note",
        color=INK2,
        va="center",
    )
    note = (f"registered rule: simultaneous {100 * facts.settings()['level']:.2f}% intervals; {dr['n_studies']:,} simulated "
            "studies per point, with standard errors at multiples of the discovery screen's; dotted line: 5%")  # fmt: skip
    end = cv.para(x0 + 13.0, top + h + 10.4, note, w - 15.0, size="note", color=INK2)
    return end + 1.0


# --- e: PC5 ---------------------------------------------------------------------------------------
def panel_e(cv, x0, w, y0) -> float:
    pc5 = ctl("PC5")
    bias = {
        q: {c: 100 * pc5["per_case"][q][c]["share_of_margin"] for c in ("I", "F")}
        for q in ("RQ2", "RQ3")
    }
    assert (
        bias["RQ2"]["F"] <= 100 * BIAS_MAX < bias["RQ3"]["F"]
    ), "the title of panel e no longer holds"
    assert all(v["F"] < v["I"] for v in bias.values())
    heading(cv, x0, y0, "e", "PC5: block placebos unbiased for RQ2, not for RQ3")
    top, h = y0 + 10.5, 15.0
    ax = cv.axes("e_ax", x0 + 13.0, top, w - 15.0, h)
    for i, (q, n) in enumerate((("RQ2", 2), ("RQ3", 3))):
        b, c = bias[q], RQ[n]
        ax.annotate("", xy=(b["F"], i), xytext=(b["I"], i), arrowprops={"arrowstyle": "-|>", "color": c["base"], "lw": 0.9,
                    "shrinkA": 3.0, "shrinkB": 3.2, "mutation_scale": 7})  # fmt: skip
        ax.plot(
            [b["I"]],
            [i],
            marker="o",
            ms=4.2,
            color=WHITE,
            mec=c["base"],
            mew=1.1,
            zorder=4,
        )
        ax.plot(
            [b["F"]],
            [i],
            marker="o",
            ms=4.2,
            color=c["base"],
            mec=WHITE,
            mew=0.4,
            zorder=5,
        )
    ax.axvline(100 * BIAS_MAX, color=INK, lw=0.8, zorder=1)
    ax.text(
        100 * BIAS_MAX,
        -0.85,
        "criterion",
        fontsize=7,
        color=INK,
        ha="center",
        va="bottom",
    )
    ax.set_ylim(1.6, -0.6)
    ax.set_yticks([0, 1])
    ax.set_yticklabels(["RQ2", "RQ3"])
    for lab, n in zip(ax.get_yticklabels(), (2, 3), strict=True):
        lab.set_color(RQ[n]["text"])
        lab.set_fontweight("bold")
    ax.tick_params(axis="y", length=0)
    ax.spines["left"].set_visible(False)
    ax.set_xlim(0, 40)
    ax.set_xticks([0, 10, 20, 30, 40])
    ax.set_xlabel("bias of the placebo contrast, % of the margin")
    y = top + h + 13.0
    x = x0 + 1.0
    for filled, lab in (
        (False, "independent control (Amendment 3)"),
        (True, "frequency-matched control F (Amendment 4)"),
    ):
        cv.ax.plot([x + 1.2], [y], marker="o", ms=3.8, color=INK2 if filled else WHITE, mec=WHITE if filled else INK2,
                   mew=0.4 if filled else 1.0)  # fmt: skip
        cv.zone((x + 0.3, y - 1.0, x + 2.1, y + 1.0), f"e_key_{filled}")
        cv.text(x + 3.2, y, lab, size="note", color=INK2, va="center")
        y += 4.0
    return y


def draw() -> Canvas:
    import matplotlib.pyplot as plt

    def layout(cv) -> float:
        y0 = 3.0
        y1 = max(panel_a(cv, L, W2, y0), panel_b(cv, L + W2 + GAP, W2, y0)) + 5.0
        y2 = panel_c(cv, y1) + 6.0
        return max(panel_d(cv, L, W2, y2), panel_e(cv, L + W2 + GAP, W2, y2))

    probe = Canvas(PAGE_MM, 320.0)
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
    paths = cv.save("figS3_controls")
    print(
        json.dumps(
            {"size_mm": [cv.w, cv.h], "check": found, "files": digest(paths)},
            indent=1,
            ensure_ascii=False,
        )
    )
