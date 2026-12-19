"""Figure 4. The confirmatory results.

(a) The four contrasts with their 95% and simultaneous intervals, and the decision of each rule.
(b) The benefit of the GO prior for each scored gene of a screen, and its pooled mean B.
(c) RQ1: the share of the benefit kept without relatives in training, beside r0.
(d) RQ2 and RQ3: the contrast before calibration, beside its block placebos.

  PYTHONPATH=src:paper/analysis .venv/bin/python -m paper.figures.fig04_primary
"""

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
    PANEL,
    RQ,
    WHITE,
    Canvas,
)

L, R = 4.0, PAGE_MM - 4.0
GAP = 8.0  # between the panels of the second row
SCREENS = facts.SCREENS
ROWS = (("RQ1", 1, "Proximity", "no relatives in training"), ("RQ2", 2, "Time", "knowledge added after the screen"),
        ("RQ3", 3, "Evidence", "phenotype and interaction evidence"), ("RQ4", 4, "Attention", "how much a gene is studied"))  # fmt: skip
WORDS = {("RQ1", "below"): "H1: more than half lost", ("RQ1", "above"): "rival: at least half kept",
         ("RQ1", "undecided"): "undecided", ("RQ3", "inside"): "H3: equivalent", ("RQ3", "below"): "rival: beyond the margin",
         ("RQ3", "above"): "beyond the margin, other side", ("RQ3", "undecided"): "cannot be decided",
         ("RQ4", "undecided"): "no detectable dependence", ("RQ4", "above"): "positive dependence",
         ("RQ4", "below"): "negative dependence"}  # fmt: skip


def num(v: float, d: int = 3) -> str:
    s = f"{v:.{d}f}"
    return ("0." + "0" * d if s == "-0." + "0" * d else s).replace("-", "−")


def heading(cv, x, y, letter, s):
    cv.letter(x, y, letter)
    cv.text(x + 5.0, y + 0.45, s, size="title")


def verdict(q: str, res: dict) -> str:
    """The decision of a question in a few words, from its decision code (section 3.8); a question that
    left the family is named by the gate that it left at (only RQ2, at G3, did)."""
    if res["in_family"]:
        return WORDS[(q, res["decision"])]
    assert q == "RQ2" and not facts.gate_report()["rq2_in"], q
    return "estimate only (gate G3)"


def ordinal(r: int) -> str:
    return (
        "lowest"
        if r == 1
        else f"{r}{'nd' if r == 2 else 'rd' if r == 3 else 'th'} lowest"
    )


def panel_a(cv, prim, y0) -> float:
    tested = [q for q, *_ in ROWS if prim[q]["in_family"]]
    decided = [q for q in tested if prim[q]["decision"] != "undecided"]
    assert (
        decided == ["RQ3"] and prim["RQ3"]["decision"] == "inside"
    ), "the title of panel a no longer holds"
    heading(
        cv,
        L,
        y0,
        "a",
        "Of the three tested contrasts, only evidence is decided: equivalent within the margin",
    )
    m, level = prim["B"]["margin"], prim["level"]
    ax_x, ax_w, top, h = 50.0, 78.0, y0 + 11.0, 41.0
    lo, hi = -0.5, 3.5
    ax = cv.axes("a_ax", ax_x, top, ax_w, h)
    for k, (q, n, *_) in enumerate(ROWS):
        res, c = prim[q], RQ[n]
        if q in (
            "RQ2",
            "RQ3",
        ):  # the equivalence margin applies to these two only (section 3.8)
            ax.add_patch(
                Rectangle((-m, k - 0.3), 2 * m, 0.6, fc=FAINT, ec="none", zorder=0)
            )
        ax.plot(
            res["simultaneous"],
            [k, k],
            color=c["base"],
            lw=0.9,
            zorder=3,
            solid_capstyle="butt",
        )
        ax.plot(
            res["ci95"],
            [k, k],
            color=c["base"],
            lw=3.4,
            zorder=4,
            solid_capstyle="butt",
        )
        ax.plot(
            [res["estimate"]],
            [k],
            marker="o",
            ms=4.6,
            color=WHITE,
            mec=c["text"],
            mew=1.2,
            zorder=5,
        )
    ax.axvline(0, color=INK2, lw=0.6, zorder=1)
    ax.set_ylim(hi, lo)
    ax.set_yticks([])
    ax.spines["left"].set_visible(False)
    ax.set_xlim(-0.075, 0.075)
    ticks = [-0.06, -0.03, 0.0, 0.03, 0.06]
    ax.set_xticks(ticks)
    ax.set_xticklabels([num(t, 2) if t else "0" for t in ticks])
    ax.set_xlabel("difference in benefit")
    cx = ax_x + ax_w + 4.5
    cv.text(
        cx,
        top - 2.2,
        f"decision; estimate ({100 * level:.2f}% interval)",
        size="note",
        color=INK2,
        va="bottom",
    )
    for k, (q, n, name, gist) in enumerate(ROWS):
        yy, res = top + h * (k - lo) / (hi - lo), prim[q]
        cv.rich(
            L + 1.0,
            yy - 1.9,
            [(q, RQ[n]["text"], "bold"), (f"  {name}", INK, "bold")],
            size="body",
            va="center",
        )
        cv.text(L + 1.0, yy + 2.1, gist, size="note", color=INK2, va="center")
        cv.text(cx, yy - 1.9, verdict(q, res), size="body", weight="bold", color=RQ[n]["text"] if res["in_family"] else INK2,
                va="center")  # fmt: skip
        a, b = res["simultaneous"]
        cv.text(
            cx,
            yy + 2.1,
            f"{num(res['estimate'])} ({num(a)} to {num(b)})",
            size="note",
            color=INK2,
            va="center",
        )
    return key_a(cv, L + 1.0, top + h + 12.5, m, level)


def key_a(cv, x, y, m, level) -> float:
    """The legend of panel a, on one line under its axis label."""
    items = (("bar", 3.4, "95% interval"), ("bar", 0.9, f"simultaneous {100 * level:.2f}% interval"),
             ("band", None, f"margin $\\pm\\delta B$ = ±{m:.3f} (RQ2, RQ3)"))  # fmt: skip
    for kind, lw, lab in items:
        if kind == "bar":
            cv.ax.plot(
                [x, x + 6.0], [y, y], color=INK2, lw=lw, solid_capstyle="butt", zorder=3
            )
        else:
            cv.box(
                "key_band",
                x,
                y - 1.3,
                6.0,
                2.6,
                fc=FAINT,
                ec="none",
                r=0.2,
                register=False,
            )
        cv.zone((x, y - 1.3, x + 6.0, y + 1.3), f"key_{lab}")
        cv.text(x + 7.6, y, lab, size="note", color=INK2, va="center")
        x += 7.6 + cv.width_of(lab, "note") + 6.0
    return y + 3.0


def benefit(s: str) -> np.ndarray:
    """The benefit of the registered GO graph for each scored gene of a screen (gate G9)."""
    g = facts.per_gene(s)
    return g["b_full"][g["scored"]]


def rows(ax, labels, k_last, colors=None):
    ax.set_ylim(k_last + 0.6, -0.6)
    ax.set_yticks(range(len(labels)))
    ax.set_yticklabels(labels)
    for lab, c in zip(
        ax.get_yticklabels(), colors or [None] * len(labels), strict=True
    ):
        if c:
            lab.set_color(c)
            lab.set_fontweight("bold")
    ax.tick_params(axis="y", length=0)
    ax.spines["left"].set_visible(False)


def panel_b(cv, prim, x0, w, y0) -> float:
    heading(cv, x0, y0, "b", "The GO prior helps every screen")
    top, h = y0 + 10.5, 32.0
    ax = cv.axes("b_ax", x0 + 13.0, top, w - 14.0, h)
    means = []
    for k, s in enumerate(SCREENS):
        b = benefit(s)
        p5, p25, p50, p75, p95 = np.percentile(b, [5, 25, 50, 75, 95])
        ax.plot([p5, p95], [k, k], color=INK2, lw=0.7, zorder=2, solid_capstyle="butt")
        ax.add_patch(
            Rectangle(
                (p25, k - 0.24), p75 - p25, 0.48, fc=PANEL, ec=INK2, lw=0.6, zorder=3
            )
        )
        ax.plot([p50, p50], [k - 0.24, k + 0.24], color=INK2, lw=0.9, zorder=4)
        ax.plot(
            [b.mean()],
            [k],
            marker="o",
            ms=4.0,
            color=DARK,
            mec=WHITE,
            mew=0.4,
            zorder=5,
        )
        means.append(b.mean())
    B, k = prim["B"], len(SCREENS)
    assert (
        abs(float(np.mean(means)) - B["estimate"]) < 1e-6 and min(means) > 0
    ), "panel b no longer holds"
    ax.plot(B["ci95"], [k, k], color=DARK, lw=3.0, solid_capstyle="butt", zorder=4)
    ax.plot(
        [B["estimate"]],
        [k],
        marker="o",
        ms=4.6,
        color=WHITE,
        mec=DARK,
        mew=1.2,
        zorder=5,
    )
    ax.text(
        B["ci95"][1] + 0.06,
        k,
        f"$B$ = {B['estimate']:.2f}",
        fontsize=8,
        color=DARK,
        va="center",
        ha="left",
    )
    ax.axvline(0, color=INK2, lw=0.6, zorder=1)
    rows(ax, [facts.SHORT[s] for s in SCREENS] + ["pooled"], k)
    ax.set_xlim(-0.3, 1.0)
    ax.set_xticks([0, 0.5, 1.0])
    ax.set_xticklabels(["0", "0.5", "1"])
    ax.set_xlabel("benefit per gene")
    return top + h + 10.5


def panel_c(cv, prim, fp, x0, w, y0) -> float:
    rs, pooled, c = fp["retained_share_rq1"], prim["RQ1"]["retained_share"], RQ[1]
    heading(cv, x0, y0, "c", f"RQ1: {pooled['estimate']:.0%} of the benefit kept")
    top, h = y0 + 10.5, 32.0
    ax = cv.axes("c_ax", x0 + 13.0, top, w - 14.0, h)
    for k, s in enumerate(SCREENS):
        v = rs[s]
        assert v["r0"] == prim["RQ1"]["r0"][s]
        ax.plot(
            v["ci95"], [k, k], color=c["base"], lw=1.6, solid_capstyle="butt", zorder=3
        )
        ax.plot(
            [v["estimate"]],
            [k],
            marker="o",
            ms=4.0,
            color=c["base"],
            mec=WHITE,
            mew=0.4,
            zorder=4,
        )
        ax.plot(
            [v["r0"]], [k], marker="|", ms=7.0, mew=1.3, color=INK, zorder=5, ls="none"
        )
    k = len(SCREENS)
    ax.plot(
        pooled["ci95"], [k, k], color=c["text"], lw=3.0, solid_capstyle="butt", zorder=3
    )
    ax.plot(
        [pooled["estimate"]],
        [k],
        marker="o",
        ms=4.6,
        color=WHITE,
        mec=c["text"],
        mew=1.2,
        zorder=4,
    )
    ax.axvline(0.5, color=INK2, lw=0.6, ls=(0, (2.0, 1.4)), zorder=1)
    ax.text(
        rs[SCREENS[0]]["r0"],
        -0.75,
        "$r_0$",
        fontsize=8,
        color=INK,
        ha="center",
        va="bottom",
    )
    ax.text(0.5, -0.75, "one half", fontsize=7, color=INK2, ha="center", va="bottom")
    rows(ax, [facts.SHORT[s] for s in SCREENS] + ["pooled"], k)
    ax.set_xlim(0.4, 0.9)
    ax.set_xticks([0.5, 0.6, 0.7, 0.8])
    ax.set_xticklabels(["0.5", "0.6", "0.7", "0.8"])
    ax.set_xlabel("benefit kept, disjoint ÷ random")
    return top + h + 10.5


def pooled_placebos(prim, q) -> np.ndarray:
    """The pooled placebo contrasts of a question, the mean over its screens placebo by placebo, as
    the primary analysis pooled them; checked against its reported mean."""
    p = np.mean([facts.per_gene(s)[f"placebo_{q}"] for s in prim[q]["screens"]], axis=0)
    assert abs(float(p.mean()) - prim[q]["placebo_mean"]) < 1e-5, q
    return p


def panel_d(cv, prim, x0, w, y0) -> float:
    pl = {q: pooled_placebos(prim, q) for q in ("RQ2", "RQ3")}
    for (
        q,
        p,
    ) in pl.items():  # rank 1 is the lowest of the real contrast and its placebos
        assert (
            prim[q]["rank_among_placebos"]
            == int((p < prim[q]["uncalibrated"]).sum()) + 1
        ), q
    assert (
        prim["RQ2"]["rank_among_placebos"] == 1
    ), "the title of panel d no longer holds"
    heading(cv, x0, y0, "d", f"RQ2 lies below all {len(pl['RQ2'])} placebos")
    top, h = y0 + 10.5, 32.0
    ax = cv.axes("d_ax", x0 + 11.0, top, w - 12.0, h)
    lim, rng = (-0.03, 0.008), np.random.default_rng(3)
    for k, (q, n) in enumerate((("RQ2", 2), ("RQ3", 3))):
        res, c, p = prim[q], RQ[n], pl[q]
        ax.plot(p, k + rng.uniform(-0.14, 0.14, len(p)), marker="o", ms=2.6, color=MUTED, mec=WHITE, mew=0.2, ls="none",
                zorder=3)  # fmt: skip
        ax.plot([p.mean()] * 2, [k - 0.3, k + 0.3], color=INK2, lw=1.0, zorder=4)
        ax.plot(
            [res["uncalibrated"]],
            [k],
            marker="o",
            ms=5.0,
            color=c["base"],
            mec=WHITE,
            mew=0.5,
            zorder=5,
        )
        lab = f"{ordinal(res['rank_among_placebos'])} of {res['placebos'] + 1}"
        if (
            res["uncalibrated"] < p.min()
        ):  # the real contrast stands apart: label it from above
            ax.text(
                res["uncalibrated"],
                k - 0.36,
                lab,
                fontsize=7,
                color=c["text"],
                ha="left",
                va="bottom",
            )
        else:  # among its placebos: label the group from the left, clear of the zero line
            ax.text(
                min(p.min(), res["uncalibrated"], 0.0) - 0.0022,
                k,
                lab,
                fontsize=7,
                color=c["text"],
                ha="right",
                va="center",
            )
    ax.axvline(0, color=INK2, lw=0.6, zorder=1)
    ax.set_ylim(1.75, -0.85)
    ax.set_yticks([0, 1])
    ax.set_yticklabels(["RQ2", "RQ3"])
    for lab, n in zip(ax.get_yticklabels(), (2, 3), strict=True):
        lab.set_color(RQ[n]["text"])
        lab.set_fontweight("bold")
    ax.tick_params(axis="y", length=0)
    ax.spines["left"].set_visible(False)
    ax.set_xlim(*lim)
    ticks = [-0.03, -0.02, -0.01, 0.0]
    ax.set_xticks(ticks)
    ax.set_xticklabels([num(t, 2) if t else "0" for t in ticks])
    ax.set_xlabel("contrast before calibration")
    x, y = x0 + 1.0, top + h + 12.5
    for kind, lab in (
        ("real", "real contrast"),
        ("dot", "placebo"),
        ("bar", "placebo mean"),
    ):
        if kind == "real":
            for j, n in enumerate((2, 3)):
                cv.ax.plot(
                    [x + 1.2 + 2.2 * j],
                    [y],
                    marker="o",
                    ms=4.0,
                    color=RQ[n]["base"],
                    mec=WHITE,
                    mew=0.4,
                )
            cv.zone((x + 0.4, y - 1.0, x + 4.2, y + 1.0), "d_key_real")
            tx = x + 5.4
        elif kind == "dot":
            x, y = x0 + 1.0, y + 3.8  # the placebos on a second line
            cv.ax.plot(
                [x + 1.2], [y], marker="o", ms=2.6, color=MUTED, mec=WHITE, mew=0.2
            )
            cv.zone((x + 0.4, y - 0.8, x + 2.0, y + 0.8), "d_key_dot")
            tx = x + 3.2
        else:
            cv.ax.plot([x + 1.2, x + 1.2], [y - 1.3, y + 1.3], color=INK2, lw=1.0)
            cv.zone((x + 0.8, y - 1.3, x + 1.6, y + 1.3), "d_key_bar")
            tx = x + 3.2
        cv.text(tx, y, lab, size="note", color=INK2, va="center")
        x = tx + cv.width_of(lab, "note") + 5.0
    return y + 3.0


def layout(cv, prim, fp) -> float:
    y = panel_a(cv, prim, 3.0) + 5.0
    # c carries the reading of RQ1 -- the observed retained share against the reference r0 -- so it
    # takes the room, at the cost of a tenth of the width of each of its neighbours
    span = R - L - 2 * GAP
    ws = [span * f for f in (0.30, 0.40, 0.30)]
    xs = [L, L + ws[0] + GAP, L + ws[0] + ws[1] + 2 * GAP]
    return max(
        panel_b(cv, prim, xs[0], ws[0], y),
        panel_c(cv, prim, fp, xs[1], ws[1], y),
        panel_d(cv, prim, xs[2], ws[2], y),
    )


def draw() -> Canvas:
    import matplotlib.pyplot as plt

    prim, fp = facts.primary(), facts.secondary("from_primary")
    probe = Canvas(PAGE_MM, 300.0)
    h = layout(probe, prim, fp)
    plt.close(probe.fig)
    cv = Canvas(PAGE_MM, round(h + 2.0, 1))
    layout(cv, prim, fp)
    return cv


if __name__ == "__main__":
    import json

    from paper.figures.style import digest

    cv = draw()
    found = cv.check()
    paths = cv.save("fig04_primary")
    print(
        json.dumps(
            {"size_mm": [cv.w, cv.h], "check": found, "files": digest(paths)},
            indent=1,
            ensure_ascii=False,
        )
    )
