"""Supplementary Figure 1. The confirmatory contrasts in each screen.

(a) theta_1 to theta_4 of each screen beside the pooled estimate: per screen with the 95% interval of
the primary analysis (none for theta_4, whose interval is computed pooled only), pooled with its 95% and
simultaneous intervals; RQ2 and RQ3 calibrated by the screen's own block placebos, beside the screen's
margin. (b) RQ2 and RQ3: each screen's contrast before calibration, among its own block placebos.

  PYTHONPATH=src:paper/analysis .venv/bin/python -m paper.figures.figS1_screens
"""

import numpy as np
from matplotlib.patches import Rectangle

from paper.figures import facts
from paper.figures.style import FAINT, INK, INK2, MUTED, PAGE_MM, RQ, WHITE, Canvas

L, R = 4.0, PAGE_MM - 4.0
SCREENS = facts.SCREENS
LAB_W = 31.0  # the row labels
GAP = 6.0
PITCH_A, PITCH_B = 5.4, 5.6  # mm per row
COLS = (("RQ1", 1, (-0.03, 0.08), [0.0, 0.03, 0.06]), ("RQ2", 2, (-0.055, 0.03), [-0.04, -0.02, 0.0, 0.02]),
        ("RQ3", 3, (-0.02, 0.02), [-0.01, 0.0, 0.01]), ("RQ4", 4, (-0.08, 0.08), [-0.05, 0.0, 0.05]))  # fmt: skip


def num(t: float) -> str:
    return "0" if t == 0 else f"{t:g}".replace("-", "−")


def heading(cv, x, y, letter, s):
    cv.letter(x, y, letter)
    cv.text(x + 5.0, y + 0.45, s, size="title")


def row_labels(cv, top, pitch, labels, markers):
    """Row labels drawn once, left of the panels, each after its screen's marker."""
    for i, (lab, mk) in enumerate(zip(labels, markers, strict=True)):
        yy = top + pitch * (i + 0.5)
        if mk:
            cv.ax.plot(
                [L + 2.0],
                [yy],
                marker=mk,
                ms=3.6,
                color=INK2,
                mec=WHITE,
                mew=0.3,
                ls="none",
                zorder=6,
            )
            cv.zone((L + 1.0, yy - 1.0, L + 3.0, yy + 1.0), f"mk_{top:.0f}_{i}")
        cv.text(L + 4.6, yy, lab, va="center", color=INK)


def takeaways(prim, margins) -> dict:
    """One line per question, each true of every screen's row; checked here, so a changed result stops
    the figure instead of mislabelling it."""
    ps = {q: prim[q]["per_screen"] for q in ("RQ1", "RQ2", "RQ3", "RQ4")}
    n = len(SCREENS)
    for (
        q,
        v,
    ) in (
        ps.items()
    ):  # every pooled estimate is the mean of its screens' (equal weights), as the legend says
        assert (
            abs(
                float(np.mean([v[s]["estimate"] for s in SCREENS]))
                - prim[q]["estimate"]
            )
            < 1e-5
        ), q
    above1 = sum(ps["RQ1"][s]["estimate"] > 0 for s in SCREENS)
    below2 = sum(ps["RQ2"][s]["ci95"][1] < 0 for s in SCREENS)
    inside3 = sum(
        -margins[s] < ps["RQ3"][s]["ci95"][0] and ps["RQ3"][s]["ci95"][1] < margins[s]
        for s in SCREENS
    )
    above4 = sum(ps["RQ4"][s]["estimate"] > 0 for s in SCREENS)
    assert not prim["RQ2"]["in_family"]
    every = lambda k: "every screen" if k == n else f"{k} of {n} screens"  # noqa: E731
    return {"RQ1": f"estimate above 0 in {every(above1)}",
            "RQ2": f"estimate only; interval below 0 in {every(below2)}",
            "RQ3": f"interval inside the screen's margin in {every(inside3)}",
            "RQ4": f"{above4} of {n} estimates above 0; interval pooled only"}  # fmt: skip


def column(cv, name, x, top, w, q, n, lim, ticks, prim, margins):
    c, res = RQ[n], prim[q]
    k = len(SCREENS)
    ax = cv.axes(name, x, top, w, PITCH_A * (k + 1))
    vals = []
    for i, s in enumerate(SCREENS):
        ps = res["per_screen"][s]
        if q in ("RQ2", "RQ3"):  # each screen's own margin, delta times its own benefit
            ax.add_patch(
                Rectangle(
                    (-margins[s], i - 0.34),
                    2 * margins[s],
                    0.68,
                    fc=FAINT,
                    ec="none",
                    zorder=0,
                )
            )
        if "ci95" in ps:
            ax.plot(
                ps["ci95"],
                [i, i],
                color=c["base"],
                lw=1.4,
                solid_capstyle="butt",
                zorder=3,
            )
            vals += ps["ci95"]
        ax.plot([ps["estimate"]], [i], marker=facts.MARKERS[s], ms=3.8, color=c["base"], mec=WHITE, mew=0.4, ls="none",
                zorder=4)  # fmt: skip
        vals.append(ps["estimate"])
    if q in ("RQ2", "RQ3"):
        m = prim["B"]["margin"]
        ax.add_patch(
            Rectangle((-m, k - 0.34), 2 * m, 0.68, fc=FAINT, ec="none", zorder=0)
        )
    ax.plot(
        res["simultaneous"],
        [k, k],
        color=c["base"],
        lw=0.9,
        solid_capstyle="butt",
        zorder=3,
    )
    ax.plot(
        res["ci95"], [k, k], color=c["base"], lw=3.0, solid_capstyle="butt", zorder=4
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
    vals += (
        res["simultaneous"]
        + [margins[s] for s in SCREENS]
        + [-margins[s] for s in SCREENS]
    )
    assert lim[0] < min(vals) and max(vals) < lim[1], (q, min(vals), max(vals))
    ax.axvline(0, color=INK2, lw=0.6, zorder=1)
    ax.set_ylim(k + 0.5, -0.5)
    ax.set_yticks([])
    ax.spines["left"].set_visible(False)
    ax.set_xlim(*lim)
    ax.set_xticks(ticks)
    ax.set_xticklabels([num(t) for t in ticks])
    ax.set_xlabel(f"$\\theta_{n}$" + (", calibrated" if q in ("RQ2", "RQ3") else ""))
    return ax


def panel_a(cv, prim, margins, y0) -> float:
    heading(
        cv,
        L,
        y0,
        "a",
        "The four contrasts in each screen, beside their pooled estimate",
    )
    say = takeaways(prim, margins)
    x0 = L + LAB_W
    w = (R - x0 - 3 * GAP) / 4
    head = y0 + 9.0
    bottoms = []
    for j, (q, n, _lim, _ticks) in enumerate(COLS):
        x = x0 + j * (w + GAP)
        cv.rich(
            x,
            cv.baseline(head, "body"),
            [(q, RQ[n]["text"], "bold"), (f"  {RQ[n]['name']}", INK, "bold")],
            size="body",
            va="baseline",
        )
        bottoms.append(
            cv.para(x, head + 4.6, say[q], w, size="note", color=INK2, caps=True)
        )
    top = max(bottoms) + 2.6
    for j, (q, n, lim, ticks) in enumerate(COLS):
        column(
            cv, f"a_{q}", x0 + j * (w + GAP), top, w, q, n, lim, ticks, prim, margins
        )
    k = len(SCREENS)
    row_labels(
        cv,
        top,
        PITCH_A,
        [facts.LABEL[s] for s in SCREENS] + ["pooled"],
        [facts.MARKERS[s] for s in SCREENS] + [None],
    )
    return key_a(cv, L + 1.0, top + PITCH_A * (k + 1) + 13.0, prim)


def key_a(cv, x, y, prim) -> float:
    level = prim["level"]
    for kind, lab in (("screen", "one screen, 95% interval"), ("pooled", f"pooled: 95% and simultaneous {100 * level:.2f}% interval"),
                      ("band", "margin $\\pm\\delta B$ of the screen, or pooled")):  # fmt: skip
        if kind == "screen":
            cv.ax.plot(
                [x, x + 6.0],
                [y, y],
                color=INK2,
                lw=1.4,
                solid_capstyle="butt",
                zorder=3,
            )
            cv.ax.plot(
                [x + 3.0],
                [y],
                marker="o",
                ms=3.4,
                color=INK2,
                mec=WHITE,
                mew=0.4,
                zorder=4,
            )
        elif kind == "pooled":
            cv.ax.plot(
                [x - 1.0, x + 7.0],
                [y, y],
                color=INK2,
                lw=0.9,
                solid_capstyle="butt",
                zorder=3,
            )
            cv.ax.plot(
                [x + 0.8, x + 5.2],
                [y, y],
                color=INK2,
                lw=3.0,
                solid_capstyle="butt",
                zorder=4,
            )
            cv.ax.plot(
                [x + 3.0],
                [y],
                marker="o",
                ms=4.0,
                color=WHITE,
                mec=INK,
                mew=1.0,
                zorder=5,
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
        cv.zone((x - 1.0, y - 1.3, x + 7.0, y + 1.3), f"key_{kind}")
        cv.text(x + 8.4, y, lab, size="note", color=INK2, va="center")
        x += 8.4 + cv.width_of(lab, "note") + 6.0
    return y + 3.0


def placebos(prim, q, s) -> tuple:
    p = facts.per_gene(s)[f"placebo_{q}"]
    ps = prim[q]["per_screen"][s]
    assert abs(float(p.mean()) - ps["placebo_mean"]) < 1e-6, (q, s)
    return p, ps["uncalibrated"]


def strips(cv, name, x, top, w, q, n, lim, ticks, prim, labels):
    k = len(SCREENS)
    ax = cv.axes(name, x, top, w, PITCH_B * k)
    rng = np.random.default_rng(5)
    for i, s in enumerate(SCREENS):
        p, u = placebos(prim, q, s)
        assert lim[0] < min(p.min(), u) and max(p.max(), u) < lim[1], (q, s)
        ax.plot(p, i + rng.uniform(-0.17, 0.17, len(p)), marker="o", ms=2.5, color=MUTED, mec=WHITE, mew=0.2, ls="none",
                zorder=3)  # fmt: skip
        ax.plot([p.mean()] * 2, [i - 0.32, i + 0.32], color=INK2, lw=1.0, zorder=4)
        ax.plot(
            [u],
            [i],
            marker=facts.MARKERS[s],
            ms=4.6,
            color=RQ[n]["base"],
            mec=WHITE,
            mew=0.5,
            ls="none",
            zorder=5,
        )
    ax.axvline(0, color=INK2, lw=0.6, zorder=1)
    ax.set_ylim(k - 0.5, -0.5)
    ax.set_yticks(range(k))
    ax.set_yticklabels([facts.SHORT[s] for s in SCREENS] if labels else [])
    ax.tick_params(axis="y", length=0)
    ax.spines["left"].set_visible(False)
    ax.set_xlim(*lim)
    ax.set_xticks(ticks)
    ax.set_xticklabels([num(t) for t in ticks])
    ax.set_xlabel("contrast before calibration")
    return ax


def says_b(prim) -> dict:
    out = {}
    pl = {q: {s: placebos(prim, q, s) for s in SCREENS} for q in ("RQ2", "RQ3")}
    below = [s for s in SCREENS if pl["RQ2"][s][1] < pl["RQ2"][s][0].min()]
    above = [s for s in SCREENS if pl["RQ2"][s][1] > pl["RQ2"][s][0].max()]
    assert len(below) + len(above) == len(
        SCREENS
    ), "the RQ2 line of panel b no longer holds"
    names = [facts.SHORT[s] for s in below]
    lst = ", ".join(names[:-1]) + " and " + names[-1] if len(names) > 1 else names[0]
    out["RQ2"] = f"below all its placebos in {lst}" + (
        f"; above all in {', '.join(facts.SHORT[s] for s in above)}" if above else ""
    )
    inside = sum(p.min() <= u <= p.max() for p, u in pl["RQ3"].values())
    out["RQ3"] = f"within its placebos' range in {inside} of {len(SCREENS)} screens"
    return out


def panel_b(cv, prim, y0) -> float:
    n_pl = len(facts.per_gene(SCREENS[0])["placebo_RQ2"])
    heading(
        cv,
        L,
        y0,
        "b",
        f"Each screen's real contrast among its own {n_pl} block placebos",
    )
    say = says_b(prim)
    x0 = L + 16.0
    w = (R - x0 - 10.0) / 2
    head = y0 + 9.0
    specs = (("RQ2", 2, (-0.04, 0.016), [-0.03, -0.02, -0.01, 0.0, 0.01]), ("RQ3", 3, (-0.006, 0.01), [-0.004, 0.0, 0.004, 0.008]))  # fmt: skip
    bottoms = []
    for j, (q, n, *_) in enumerate(specs):
        x = x0 + j * (w + 10.0)
        cv.rich(
            x,
            cv.baseline(head, "body"),
            [(q, RQ[n]["text"], "bold"), (f"  {RQ[n]['name']}", INK, "bold")],
            size="body",
            va="baseline",
        )
        bottoms.append(
            cv.para(x, head + 4.6, say[q], w, size="note", color=INK2, caps=True)
        )
    top = max(bottoms) + 2.6
    for j, (q, n, lim, ticks) in enumerate(specs):
        strips(
            cv,
            f"b_{q}",
            x0 + j * (w + 10.0),
            top,
            w,
            q,
            n,
            lim,
            ticks,
            prim,
            labels=j == 0,
        )
    return key_b(cv, L + 1.0, top + PITCH_B * len(SCREENS) + 13.0)


def key_b(cv, x, y) -> float:
    for kind, lab in (
        ("real", "real contrast, before calibration"),
        ("dot", "block placebo"),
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
            cv.zone((x + 0.4, y - 1.0, x + 4.2, y + 1.0), "b_key_real")
            tx = x + 5.4
        elif kind == "dot":
            cv.ax.plot(
                [x + 1.2], [y], marker="o", ms=2.5, color=MUTED, mec=WHITE, mew=0.2
            )
            cv.zone((x + 0.4, y - 0.8, x + 2.0, y + 0.8), "b_key_dot")
            tx = x + 3.2
        else:
            cv.ax.plot([x + 1.2, x + 1.2], [y - 1.3, y + 1.3], color=INK2, lw=1.0)
            cv.zone((x + 0.8, y - 1.3, x + 1.6, y + 1.3), "b_key_bar")
            tx = x + 3.2
        cv.text(tx, y, lab, size="note", color=INK2, va="center")
        x = tx + cv.width_of(lab, "note") + 6.0
    return y + 3.0


def draw() -> Canvas:
    import matplotlib.pyplot as plt

    prim = facts.primary()
    pc8 = facts.secondary("pc8_screens")
    margins = {s: pc8[s]["margin"] for s in SCREENS}
    for s in SCREENS:  # the margin of a screen is delta times its own benefit
        g = facts.per_gene(s)
        assert (
            abs(margins[s] - prim["delta"] * float(g["b_full"][g["scored"]].mean()))
            < 1e-5
        ), s

    def layout(cv) -> float:
        y = panel_a(cv, prim, margins, 3.0)
        return panel_b(cv, prim, y + 7.0)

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
    paths = cv.save("figS1_screens")
    print(
        json.dumps(
            {"size_mm": [cv.w, cv.h], "check": found, "files": digest(paths)},
            indent=1,
            ensure_ascii=False,
        )
    )
