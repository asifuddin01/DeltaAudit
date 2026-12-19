"""Figure 6. Time and evidence. (a, b) The RQ2 and RQ3 contrasts under every registered secondary
version that recomputes them (secondary plan, items 1, 3 to 5, 7 and 9), calibrated by the primary
placebos where the version is in benefit units; (c, d) PC8 at each screen's own size: planted
hindsight built from the outcome, beside the screen's own estimate, both as shares of its margin.

  PYTHONPATH=src:paper/analysis .venv/bin/python -m paper.figures.fig06_time_evidence
"""

from paper.figures import facts
from paper.figures import forest as fo
from paper.figures.style import INK, INK2, PAGE_MM, RQ, WHITE, Canvas

L, R = 4.0, PAGE_MM - 4.0
HALF = (R - L - 8.0) / 2  # two columns, 8 mm apart
LAB_W = 37.0  # row labels
PITCH = 4.2
CONFIGS = (("new:1", "1 new term per gene"), ("new:3", "3 new terms per gene"), ("new:10", "10 new terms per gene"),
           ("copied:3", "3 copied terms per gene"), ("copied:10", "10 copied terms per gene"))  # fmt: skip


def rq2_items(prim) -> list:
    v, fp, cd = (
        facts.secondary("rq2_versions"),
        facts.secondary("from_primary"),
        facts.secondary("cluster_disjoint"),
    )
    dg, left = fp["theta2_by_date_group"], fp["without_least_reliable_screen"]
    own = [v["per_screen"][s]["own_papers_pairs_removed"] for s in facts.SCREENS]
    assert not any(
        own
    ), "the screens' own papers now annotate pairs: give their row an interval"
    pair = {
        g: ", ".join(facts.SHORT[s] for s in dg[g]["screens"])
        for g in ("replogle", "nadig")
    }
    groups = [
        ("Registered test", [{"label": "block-matched control", "registered": True, "t": fo.iv(prim["RQ2"])}]),
        ("Date groups", [{"label": pair["replogle"], "t": fo.iv(dg["replogle"])},
                         {"label": pair["nadig"], "t": fo.iv(dg["nadig"])},
                         {"label": f"{pair['nadig']}, earlier date", "t": fo.calibrated(v["dated_2021"])}]),
        ("Control and dating", [{"label": "term-matched control\u2020", "t": fo.calibrated(v["matched_removal"])},
                                {"label": "second dating\u2021", "t": fo.iv(v["second_dating"])},
                                {"label": "own papers removed", "t": "no annotation cites them"}]),
        ("Folds and screens", [{"label": "cluster-disjoint folds", "t": fo.calibrated(cd["theta2"])},
                               {"label": f"without {facts.SHORT[left['screen_left_out']]}", "t": fo.iv(left["theta2"])}]),
        ("Total contrast $U$, no control", [{"label": "all genes", "noband": True, "t": fo.iv(prim["RQ2"]["U_secondary"])},
                                          {"label": "genes with a late pair", "noband": True, "t": fo.iv(fp["U_among_genes_with_a_late_pair"])},
                                          {"label": "cluster-disjoint folds", "noband": True, "t": fo.iv(cd["U"])},
                                          {"label": f"{pair['nadig']}, earlier date", "noband": True, "t": fo.iv(v["U_dated_2021"])}]),
    ]  # fmt: skip
    return fo.rows(groups)


def rq3_items(prim) -> list:
    c, cd, st, pr = (
        facts.secondary(n)
        for n in ("rq3_controls", "cluster_disjoint", "settings", "predictors")
    )
    left = facts.secondary("from_primary")["without_least_reliable_screen"]
    groups = [
        ("Registered test", [{"label": "matched removal", "registered": True, "t": fo.iv(prim["RQ3"])}]),
        ("Control", [{"label": "same-aspect substitutes", "t": fo.calibrated(c["same_aspect"])},
                     {"label": "unmatched removal", "t": fo.calibrated(c["unmatched"])},
                     {"label": "block placebos as control", "t": fo.iv(c["block_placebos"])}]),
        ("Folds and screens", [{"label": "cluster-disjoint folds", "t": fo.calibrated(cd["theta3"])},
                               {"label": f"without {facts.SHORT[left['screen_left_out']]}", "t": fo.iv(left["theta3"])}]),
        ("Neighbour average, prior", [{"label": f"$k$ = {st[k]['k']}", "t": fo.calibrated(st[k]["theta3"])} for k in ("k=5", "k=10", "k=50")]
         + [{"label": f"$S$ \u2265 {st[k]['threshold']:g}", "t": fo.calibrated(st[k]["theta3"])} for k in ("tau=0", "tau=0.05", "tau=0.2")]
         + [{"label": "terms propagated", "t": fo.calibrated(st["propagated"]["theta3"])}]),
        ("Predictor", [{"label": "P1: kernel ridge", "t": fo.calibrated(pr["P1"]["theta3"])},
                       {"label": "P2: graph-embedding ridge", "t": fo.calibrated(pr["P2"]["theta3"])}]),
    ]  # fmt: skip
    return fo.rows(groups)


def forest_panel(
    cv, letter, title, x0, y0, its, color, lim, ticks, xlabel, margin
) -> float:
    cv.letter(x0, y0, letter)
    cv.text(x0 + 5.0, y0 + 0.45, title, size="title")
    top = y0 + 10.0
    fo.labels(cv, x0 + 1.0, top, PITCH, its)
    fo.column(cv, f"{letter}_ax", x0 + LAB_W + 3.0, top, HALF - LAB_W - 3.0, PITCH, its, "t", lim, ticks, color, xlabel, band=margin,
              fmt=lambda t: "0" if t == 0 else f"{t:.2f}".replace("-", "\u2212"))  # fmt: skip
    return top + PITCH * len(its) + 10.0


def pc8_panel(cv, letter, q, x0, y0, prim, pc8) -> float:
    beyond = {
        s: all(pc8[s][q][c]["beyond_margin"] for c, _ in CONFIGS) for s in facts.SCREENS
    }
    for s in facts.SCREENS:  # the flag is the mean planted contrast beyond the margin
        for c, _ in CONFIGS:
            d = pc8[s][q][c]
            assert d["beyond_margin"] == (
                d["mean_planted_minus_placebo_mean"] < -pc8[s]["margin"]
            ), (s, q, c)
    cv.letter(x0, y0, letter)
    n = sum(beyond.values())
    where = f"all {n}" if n == len(beyond) else f"{n} of {len(beyond)}"
    cv.text(
        x0 + 5.0,
        y0 + 0.45,
        f"{q}: all plantings past the margin in {where} screens",
        size="title",
    )
    top, pitch = y0 + 10.0, 6.2
    rows = [*CONFIGS, ("observed", "estimate, calibrated")]
    ax = cv.axes(
        f"{letter}_ax", x0 + LAB_W + 3.0, top, HALF - LAB_W - 3.0, pitch * len(rows)
    )
    off = dict(zip(facts.SCREENS, (-0.3, -0.1, 0.1, 0.3), strict=True))
    for i, (c, lab) in enumerate(rows):
        cv.text(
            x0 + 1.0,
            top + pitch * (i + 0.5),
            lab,
            color=INK,
            weight="bold" if c == "observed" else "normal",
            va="center",
        )
        for s in facts.SCREENS:
            m = pc8[s]["margin"]
            if c == "observed":
                v, col, ms = (
                    prim[q]["per_screen"][s]["estimate"] / m,
                    RQ[2 if q == "RQ2" else 3]["base"],
                    3.8,
                )
            else:
                v, col, ms = (
                    pc8[s][q][c]["mean_planted_minus_placebo_mean"] / m,
                    INK2,
                    3.2,
                )
            ax.plot(
                [v],
                [i + off[s]],
                marker=facts.MARKERS[s],
                ms=ms,
                color=col,
                mec=WHITE,
                mew=0.4,
                ls="none",
                zorder=4,
            )
    ax.axvline(-1, color=INK, lw=0.8, zorder=2)
    ax.axvline(0, color=INK2, lw=0.6, zorder=1)
    ax.set_xscale("symlog", linthresh=1.0, linscale=0.6)
    ax.set_xlim(-60, 2.5)
    ticks = [-30, -10, -3, -1, 0, 1]
    ax.set_xticks(ticks)
    ax.set_xticklabels(["\u221230", "\u221210", "\u22123", "\u22121", "0", "1"])
    ax.minorticks_off()
    ax.set_ylim(len(rows) - 0.5, -0.5)
    ax.set_yticks([])
    ax.spines["left"].set_visible(False)
    ax.set_xlabel("share of the screen's margin")
    ax.text(-1, -0.62, "margin", fontsize=7, color=INK, ha="center", va="bottom")
    # the axis runs -30, -10, -3, -1, 0, 1, so name the side rather than leave it to the caption
    ax.text(
        -34,
        -0.62,
        "beyond the margin",
        fontsize=7,
        color=INK2,
        ha="center",
        va="bottom",
    )
    return top + pitch * len(rows) + 10.0


def key(cv, x, y, color2, color3) -> float:
    for s in facts.SCREENS:
        cv.ax.plot(
            [x + 1.0],
            [y],
            marker=facts.MARKERS[s],
            ms=3.6,
            color=INK2,
            mec=WHITE,
            mew=0.4,
        )
        cv.zone((x, y - 1.0, x + 2.0, y + 1.0), f"key_{s}")
        cv.text(x + 2.8, y, facts.SHORT[s], size="note", color=INK2, va="center")
        x += 2.8 + cv.width_of(facts.SHORT[s], "note") + 4.0
    x += 3.0
    for k, (lab, cols) in enumerate(
        (
            ("planted hindsight, mean of 5 replicates", [INK2]),
            ("observed estimate", [color2, color3]),
        )
    ):
        for j, c in enumerate(cols):
            cv.ax.plot(
                [x + 1.0 + 2.2 * j],
                [y],
                marker="o",
                ms=3.8,
                color=c,
                mec=WHITE,
                mew=0.4,
            )
        cv.zone((x, y - 1.0, x + 2.2 * len(cols), y + 1.0), f"key_kind{k}")
        tx = x + 2.2 * len(cols) + 1.0
        cv.text(tx, y, lab, size="note", color=INK2, va="center")
        x = tx + cv.width_of(lab, "note") + 6.0
    return y + 3.0


def draw() -> Canvas:
    import matplotlib.pyplot as plt

    prim, pc8 = facts.primary(), facts.secondary("pc8_screens")
    i2, i3 = rq2_items(prim), rq3_items(prim)
    m = prim["B"]["margin"]
    t2 = [
        v["t"]
        for k, v in i2
        if k == "row" and not isinstance(v["t"], str) and not v.get("noband")
    ]
    t3 = [v["t"] for k, v in i3 if k == "row"]
    below2, inside3 = sum(hi < 0 for _, _, hi in t2), sum(
        -m < lo and hi < m for _, lo, hi in t3
    )
    lim2, lim3 = (-0.045, 0.02), (-0.016, 0.016)
    for lim, ts in (
        (lim2, [v["t"] for k, v in i2 if k == "row" and not isinstance(v["t"], str)]),
        (lim3, t3),
    ):
        assert all(lim[0] < lo and hi < lim[1] for _, lo, hi in ts)

    def build(cv) -> float:
        xb = L + HALF + 8.0
        ya = forest_panel(cv, "a", f"$\\theta_2$: {below2} of {len(t2)} intervals below 0", L, 3.0, i2, RQ[2]["base"], lim2,
                          [-0.04, -0.02, 0, 0.02], "restricted \u2212 control (RQ2)", m)  # fmt: skip
        yb = forest_panel(cv, "b", f"$\\theta_3$: {inside3} of {len(t3)} inside the margin", xb, 3.0, i3, RQ[3]["base"], lim3,
                          [-0.01, 0, 0.01], "restricted \u2212 control (RQ3)", m)  # fmt: skip
        y = max(ya, yb) + 4.0
        yc = pc8_panel(cv, "c", "RQ2", L, y, prim, pc8)
        yd = pc8_panel(cv, "d", "RQ3", xb, y, prim, pc8)
        return key(cv, L + 1.0, max(yc, yd) + 2.5, RQ[2]["base"], RQ[3]["base"])

    probe = Canvas(PAGE_MM, 320.0)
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
    paths = cv.save("fig06_time_evidence")
    print(
        json.dumps(
            {"size_mm": [cv.w, cv.h], "check": found, "files": digest(paths)},
            indent=1,
            ensure_ascii=False,
        )
    )
