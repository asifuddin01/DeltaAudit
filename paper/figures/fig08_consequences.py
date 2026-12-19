"""Figure 8. Consequences for benchmarks (RQ5, secondary plan item 11). (a) The skill of three
predictors under the standard evaluation and under one that removes the three kinds of knowledge that
the study examined; (b) the difference of each from the neighbour average, under both.

  PYTHONPATH=src:paper/analysis .venv/bin/python -m paper.figures.fig08_consequences
"""

from paper.figures import facts
from paper.figures.style import INK, INK2, PAGE_MM, RQ, WHITE, Canvas

L, R = 4.0, PAGE_MM - 4.0
C = RQ[5]
NAMES = {
    "na": "neighbour average",
    "kr": "P1, kernel ridge",
    "p2": "P2, graph-embedding ridge",
}
STYLE = {
    "na": (C["text"], "o", "bold"),
    "kr": (INK2, "s", "normal"),
    "p2": (INK2, "^", "normal"),
}
# the full name identifies each predictor once, on the left; the right-hand labels, which show
# the new order, carry the short name so that two long labels do not meet in the middle
SHORT = {"na": "neighbour average", "kr": "P1", "p2": "P2"}
EVAL = {"standard": ("Standard", "random folds, registered graph"),
        "restricted": ("Restricted", "relatives held out, early pairs only,\nno phenotype or interaction evidence")}  # fmt: skip


def reordering(r5) -> str:
    """How far the two orderings differ: the pairs that changed order and Spearman's rho, over the
    methods of the result including the training mean, as the text reports them."""
    ms = list(r5["standard"]["order"])
    rank = {e: {m: i for i, m in enumerate(r5[e]["order"])} for e in EVAL}
    pairs = [(a, b) for i, a in enumerate(ms) for b in ms[i + 1 :]]
    changed = sum(
        (rank["standard"][a] < rank["standard"][b])
        != (rank["restricted"][a] < rank["restricted"][b])
        for a, b in pairs
    )
    n = len(ms)
    d2 = sum((rank["standard"][m] - rank["restricted"][m]) ** 2 for m in ms)
    rho = 1 - 6 * d2 / (n * (n * n - 1))
    return f"{changed} of {len(pairs)} pairs changed order (Spearman ρ = {rho:.1f}), counting the training mean"


def panel_a(cv, r5, x0, w, y0) -> float:
    order = {e: [m for m in r5[e]["order"] if m != "mean"] for e in EVAL}
    assert (
        order["standard"] != order["restricted"]
    ), "the title of panel a no longer holds"
    cv.letter(x0, y0, "a")
    cv.text(
        x0 + 5.0,
        y0 + 0.45,
        "Restricting the evaluation reorders the predictors",
        size="title",
    )
    top, h = y0 + 22.0, 52.0
    ax = cv.axes("a_ax", x0 + 1.0, top, w - 2.0, h)
    for m in NAMES:
        col, mk, wt = STYLE[m]
        ys = [r5[e][m]["estimate"] for e in EVAL]
        ax.plot([0, 1], ys, color=col, lw=1.6 if m == "na" else 1.0, marker=mk, ms=4.6 if m == "na" else 3.8, mfc=col, mec=WHITE,
                mew=0.4, zorder=3)  # fmt: skip
        ax.text(
            -0.06,
            ys[0],
            f"{NAMES[m]}  {ys[0]:.2f}",
            fontsize=7,
            color=col,
            weight=wt,
            ha="right",
            va="center",
        )
        ax.text(
            1.06,
            ys[1],
            f"{ys[1]:.2f}  {SHORT[m]}",
            fontsize=7,
            color=col,
            weight=wt,
            ha="left",
            va="center",
        )
    lim = (-1.7, 2.45)  # room at the left for the longest name beside its value
    ax.set_xlim(*lim)
    ax.set_ylim(0.12, 0.32)
    ax.set_xticks([])
    ax.set_yticks([])
    for side in ax.spines.values():
        side.set_visible(False)
    for j, (_e, (head, sub)) in enumerate(EVAL.items()):  # over the labels of its side
        cx = x0 + 1.0 + (w - 2.0) * (j - lim[0]) / (lim[1] - lim[0])
        ha = "right" if j == 0 else "left"
        cv.text(cx, cv.baseline(top - 12.4), head, weight="bold", ha=ha, va="baseline")
        cv.lines(cx, top - 8.0, sub, size="note", color=INK2, ha=ha)
    cv.text(
        x0 + 1.0,
        top + h + 2.0,
        "skill (correlation with observed change), pooled over the four screens",
        size="note",
        color=INK2,
    )
    cv.text(x0 + 1.0, top + h + 6.6, reordering(r5), size="note", color=INK)
    return top + h + 10.6


def panel_b(cv, r5, x0, w, y0) -> float:
    d = {e: r5[e]["minus_neighbour_average"] for e in EVAL}
    p2s, p2r = d["standard"]["p2"]["ci95"], d["restricted"]["p2"]["ci95"]
    assert p2s[1] < 0 < p2r[0], "the title of panel b no longer holds"
    cv.letter(x0, y0, "b")
    cv.text(x0 + 5.0, y0 + 0.45, "P2 overtakes the neighbour average", size="title")
    top, h = y0 + 22.0, 40.0
    ax = cv.axes("b_ax", x0 + 30.0, top, w - 31.0, h)
    rows = [("kr", "P1 − neighbour average"), ("p2", "P2 − neighbour average")]
    for i, (m, lab) in enumerate(rows):
        for j, e in enumerate(EVAL):
            v = d[e][m]
            y = i + (-0.15 if j == 0 else 0.15)
            col = INK2 if j == 0 else C["text"]
            ax.plot(
                v["ci95"], [y, y], color=col, lw=1.6, solid_capstyle="butt", zorder=3
            )
            ax.plot(
                [v["estimate"]],
                [y],
                marker="o",
                ms=4.2,
                color=WHITE if j == 0 else col,
                mec=col,
                mew=1.1,
                zorder=4,
            )
        cv.lines(
            x0 + 1.0,
            top + h * (i + 0.5) / len(rows) - 1.6,
            lab.replace(" − ", " −\n"),
            color=INK,
        )
    ax.axvline(0, color=INK2, lw=0.6, zorder=1)
    ax.set_ylim(len(rows) - 0.5, -0.5)
    ax.set_yticks([])
    ax.spines["left"].set_visible(False)
    ax.set_xlim(-0.03, 0.06)
    ticks = [-0.02, 0, 0.02, 0.04, 0.06]
    ax.set_xticks(ticks)
    ax.set_xticklabels(["−0.02", "0", "0.02", "0.04", "0.06"])
    ax.set_xlabel("difference in skill")
    y, x = top + h + 12.5, x0 + 1.0
    for j, e in enumerate(EVAL):
        col = INK2 if j == 0 else C["text"]
        cv.ax.plot([x, x + 6.0], [y, y], color=col, lw=1.6, solid_capstyle="butt")
        cv.ax.plot(
            [x + 3.0],
            [y],
            marker="o",
            ms=4.2,
            color=WHITE if j == 0 else col,
            mec=col,
            mew=1.1,
        )
        cv.zone((x, y - 1.0, x + 6.0, y + 1.0), f"b_key{j}")
        lab = EVAL[e][0].lower()
        cv.text(x + 7.6, y, lab, size="note", color=INK2, va="center")
        x += 7.6 + cv.width_of(lab, "note") + 6.0
    return y + 3.0


def draw() -> Canvas:
    import matplotlib.pyplot as plt

    r5 = facts.secondary("rq5")

    def build(cv) -> float:
        wa = 100.0
        return max(
            panel_a(cv, r5, L, wa, 3.0),
            panel_b(cv, r5, L + wa + 6.0, R - L - wa - 6.0, 3.0),
        )

    probe = Canvas(PAGE_MM, 200.0)
    h = build(probe)
    plt.close(probe.fig)
    cv = Canvas(PAGE_MM, round(h + 2.0, 1))
    build(cv)
    return cv


if __name__ == "__main__":
    import json

    from paper.figures.style import digest

    cv = draw()
    found = cv.check()
    paths = cv.save("fig08_consequences")
    print(
        json.dumps(
            {"size_mm": [cv.w, cv.h], "check": found, "files": digest(paths)},
            indent=1,
            ensure_ascii=False,
        )
    )
