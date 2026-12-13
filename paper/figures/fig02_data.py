"""Figure 2. The data and the dating of knowledge: (a) the screens' public dates and the GO releases
that define early and late annotation; (b) the four confirmatory screens; (c) how much the registered
time and evidence restrictions remove from each screen's graph, and how closely their controls match.

  PYTHONPATH=src:paper/analysis .venv/bin/python -m paper.figures.fig02_data
"""

from datetime import date

from matplotlib.patches import Rectangle

from paper.figures import facts
from paper.figures.style import (
    DARK,
    INK,
    INK2,
    PAGE_MM,
    RQ,
    RULE,
    WHITE,
    Canvas,
)

L, R = 4.0, PAGE_MM - 4.0
MONTHS = (
    "Jan",
    "Feb",
    "Mar",
    "Apr",
    "May",
    "Jun",
    "Jul",
    "Aug",
    "Sep",
    "Oct",
    "Nov",
    "Dec",
)


def day(s: str) -> date:
    return date.fromisoformat(s)


def nice(s: str) -> str:
    d = day(s)
    return f"{d.day} {MONTHS[d.month - 1]} {d.year}"


def title(cv, y, letter, s):
    cv.letter(L, y, letter)
    cv.text(L + 5.0, y + 0.45, s, size="title")


def panel_a(cv, st, pub, y0) -> float:
    title(
        cv,
        y0,
        "a",
        "Early and late knowledge: each screen is dated, and so is every gene–term pair",
    )
    x0, x1 = 36.0, R - 2.0
    t0, t1 = day("2021-07-01"), day("2027-10-01")

    def X(s):
        return x0 + (x1 - x0) * (day(s) - t0).days / (t1 - t0).days

    top = y0 + 9.0
    lanes = {"screens": top + 4.0, "go": top + 17.0, "late": top + 31.0}
    axis_y = top + 43.0
    for key, lab in (
        ("screens", "Screens\nmade public"),
        ("go", "GO releases\nused"),
        ("late", "Late pairs,\nremoved in RQ2"),
    ):
        cv.text(L, lanes[key], lab, weight="bold", va="center")
    # year axis
    cv.ax.plot(
        [x0, x1], [axis_y, axis_y], color=INK2, lw=0.6, zorder=3, solid_capstyle="butt"
    )
    for yr in range(2022, 2028):
        xx = X(f"{yr}-01-01")
        cv.ax.plot([xx, xx], [axis_y, axis_y + 1.2], color=INK2, lw=0.6, zorder=3)
        cv.text(xx, axis_y + 2.4, str(yr), size="note", color=INK2, ha="center")
    cv.zone((x0, axis_y - 0.4, x1, axis_y + 1.4), "a_axis")
    groups = {"replogle": ("RPE1, K562 genome-wide", "Replogle et al.: preprint"),
              "nadig": ("HepG2, Jurkat", "Nadig et al.: data on GEO")}  # fmt: skip
    base, reg = st["base"], st["registered"]
    xb = X(base)
    for g, (cells, how) in groups.items():
        p, pre = pub[g]["public"], st["pre"][g]
        xp, xpre = X(p), X(pre)
        y = lanes["screens"]
        cv.ax.plot(
            [xp], [y], marker="D", ms=5.0, color=DARK, mec=WHITE, mew=0.6, zorder=6
        )
        cv.zone((xp - 1.2, y - 1.2, xp + 1.2, y + 1.2), f"a_screen_{g}")
        cv.text(xp + 2.4, y - 1.9, cells, weight="bold", va="center")
        cv.text(
            xp + 2.4, y + 2.0, f"{how}, {nice(p)}", size="note", color=INK2, va="center"
        )
        y = lanes["go"]
        cv.ax.plot(
            [xpre],
            [y],
            marker="o",
            ms=4.6,
            color=RQ[2]["base"],
            mec=WHITE,
            mew=0.6,
            zorder=6,
        )
        cv.zone((xpre - 1.1, y - 1.1, xpre + 1.1, y + 1.1), f"a_pre_{g}")
        cv.text(
            xpre + 2.4,
            y - 1.9,
            f"pre-screen release, {nice(pre)}",
            size="note",
            va="center",
        )
        cv.text(
            xpre + 2.4,
            y + 2.0,
            "pairs already here are early",
            size="note",
            color=INK2,
            va="center",
        )
        # the late window: from the pre-screen release to the base graph
        y = lanes["late"] + (-1.6 if g == "replogle" else 5.4)
        cv.ax.plot(
            [xpre, xb],
            [y, y],
            color=RQ[2]["base"],
            lw=3.2,
            zorder=4,
            solid_capstyle="butt",
        )
        cv.zone((xpre, y - 0.9, xb, y + 0.9), f"a_late_{g}")
        lab = (
            "late for RPE1 and K562" if g == "replogle" else "late for HepG2 and Jurkat"
        )
        cv.text(xpre, y - 1.6, lab, size="note", color=RQ[2]["text"], va="bottom")
    # the two later releases, labelled to the right with leaders
    y = lanes["go"]
    xr = X(reg)
    for xx, nm in ((xb, "base"), (xr, "reg")):
        cv.ax.plot(
            [xx], [y], marker="o", ms=4.6, color=DARK, mec=WHITE, mew=0.6, zorder=6
        )
        cv.zone((xx - 1.1, y - 1.1, xx + 1.1, y + 1.1), f"a_rel_{nm}")
    lx = xr + 3.6
    cv.path(
        [(xb, y - 1.4), (xb, y - 5.2), (lx - 0.8, y - 5.2)],
        color=RULE,
        lw=0.5,
        head=False,
    )
    cv.path(
        [(xr, y + 1.4), (xr, y + 5.2), (lx - 0.8, y + 5.2)],
        color=RULE,
        lw=0.5,
        head=False,
    )
    cv.text(lx, y - 5.2, f"base graph of RQ2\n{nice(base)}", size="note", va="center")
    cv.text(lx, y + 5.2, f"registered graph\n{nice(reg)}", size="note", va="center")
    for s in (*st["pre"].values(), base):
        xx = X(s)
        cv.ax.plot(
            [xx, xx],
            [lanes["late"] + 7.0, axis_y - 0.5],
            color=RULE,
            lw=0.5,
            ls=(0, (1.6, 1.2)),
            zorder=2,
        )
    return axis_y + 6.0


def table(cv, x0, y0, cols, rows, name, widths, align):
    """A table with a header rule: cols (header strings), rows (lists of strings)."""
    line_h, head_h = 5.0, 6.6
    w = sum(widths)
    cv.box(
        name,
        x0,
        y0,
        w,
        head_h + line_h * len(rows) + 2.4,
        fc=WHITE,
        ec="none",
        r=0.0,
        z=0,
    )
    x = x0
    for c, wd, al in zip(cols, widths, align, strict=True):
        tx = x + (wd - 1.5 if al == "right" else 1.5)
        cv.text(
            tx,
            y0 + 3.8,
            c,
            box=name,
            size="note",
            weight="bold",
            color=INK2,
            ha=al,
            va="baseline",
        )
        x += wd
    cv.ax.plot(
        [x0, x0 + w],
        [y0 + head_h - 0.8, y0 + head_h - 0.8],
        color=INK2,
        lw=0.6,
        zorder=3,
    )
    for r, row in enumerate(rows):
        y = y0 + head_h + r * line_h
        x = x0
        for k, (cell, wd, al) in enumerate(zip(row, widths, align, strict=True)):
            tx = x + (wd - 1.5 if al == "right" else 1.5)
            cv.text(
                tx,
                y + line_h / 2 + 1.35,
                cell,
                box=name,
                weight="bold" if k == 0 else "normal",
                ha=al,
                va="baseline",
            )
            x += wd
        if r < len(rows) - 1:
            cv.ax.plot(
                [x0, x0 + w], [y + line_h, y + line_h], color=RULE, lw=0.4, zorder=3
            )
    return y0 + head_h + line_h * len(rows) + 2.4


def panel_b(cv, sc, y0) -> float:
    title(
        cv,
        y0,
        "b",
        "Four confirmatory CRISPRi screens, whose outcomes were opened only after registration",
    )
    cols = [
        "Cell line",
        "Study",
        "Knockdowns",
        "Scored",
        "Measured genes",
        "Median cells",
        "Pre-screen GO release",
        "GO coverage",
    ]
    rows = [[s["label"], s["study"], facts.thousands(s["genes"]), facts.thousands(s["scored"]), facts.thousands(s["measured"]),
             f"{s['median_cells']:g}", nice(s["pre_release"]), f"{100 * s['coverage']:.1f}%"] for s in sc]  # fmt: skip
    widths = [30.0, 24.0, 18.0, 14.0, 22.0, 18.0, 32.0, 17.0]
    return table(
        cv,
        L,
        y0 + 8.0,
        cols,
        rows,
        "b_table",
        widths,
        ["left", "left", "right", "right", "right", "right", "left", "right"],
    )


def panel_c(cv, sc, rs, y0) -> float:
    title(
        cv,
        y0,
        "c",
        "What the registered restrictions remove, and how closely their controls match them",
    )
    top = y0 + 9.0
    half = (R - L - 8.0) / 2
    out = top
    for j, (q, key, lab) in enumerate(
        (
            (2, "rq2", "Late pairs removed (RQ2)"),
            (3, "rq3", "Phenotype and interaction pairs removed (RQ3)"),
        )
    ):
        x0 = L + j * (half + 8.0)
        c = RQ[q]
        cv.text(x0, top, lab, weight="bold", color=INK)
        top_bars = top + 6.2
        mx = max(
            rs[s["id"]][f"{k}_pairs"] for s in sc for k in ("rq2",)
        )  # one scale for both panels
        bar_x0, bar_w = x0 + 27.0, half - 27.0 - 30.0
        for i, s in enumerate(sc):
            r = rs[s["id"]]
            y = top_bars + i * 5.2
            cv.text(x0, y + 1.3, s["short"], va="center")
            w = bar_w * r[f"{key}_pairs"] / mx
            cv.ax.add_patch(
                Rectangle((bar_x0, y), w, 2.6, fc=c["base"], ec="none", zorder=3)
            )
            cv.zone((bar_x0, y, bar_x0 + w, y + 2.6), f"c_bar_{key}_{s['id']}")
            share = 100 * r[f"{key}_genes"] / r["genes"]
            cv.text(bar_x0 + w + 1.4, y + 1.3, f"{facts.thousands(r[f'{key}_pairs'])}  ·  {share:.0f}% of genes", size="note",
                    color=INK2, va="center")  # fmt: skip
        gap_key = f"{key}_neighbour_gap"
        worst = max(abs(rs[s["id"]][gap_key]) for s in sc)
        cv.text(x0, top_bars + 4 * 5.2 + 1.2, f"its control matches it within {100 * worst:.1f}% in neighbour pairs (gate G10)",
                size="note", color=c["text"])  # fmt: skip
        out = max(out, top_bars + 4 * 5.2 + 5.0)
    return out


def draw() -> Canvas:
    st, sc, pub, rs = (
        facts.settings(),
        facts.screens(),
        facts.public_dates(),
        facts.restrictions(),
    )

    def layout(cv):
        y = panel_a(cv, st, pub, 3.0)
        y = panel_b(cv, sc, y + 7.0)
        return panel_c(cv, sc, rs, y + 7.0)

    import matplotlib.pyplot as plt

    probe = Canvas(PAGE_MM, 300.0)
    h = layout(probe)
    plt.close(probe.fig)
    cv = Canvas(PAGE_MM, round(h + 3.0, 1))
    layout(cv)
    return cv


if __name__ == "__main__":
    import json

    from paper.figures.style import digest

    cv = draw()
    found = cv.check()
    paths = cv.save("fig02_data")
    print(
        json.dumps(
            {"size_mm": [cv.w, cv.h], "check": found, "files": digest(paths)},
            indent=1,
            ensure_ascii=False,
        )
    )
