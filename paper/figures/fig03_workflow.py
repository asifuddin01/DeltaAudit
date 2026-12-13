"""Figure 3. The registered workflow: what was fixed on the discovery screen before step 1, the blinded
gates between the two registration steps and what each decided, and the order in which the outcomes
were opened.

  PYTHONPATH=src:paper/analysis .venv/bin/python -m paper.figures.fig03_workflow
"""

from paper.figures import facts
from paper.figures.style import (
    DARK,
    INK,
    INK2,
    PAGE_MM,
    PANEL,
    RQ,
    RULE,
    WHITE,
    Canvas,
)

L, R = 4.0, PAGE_MM - 4.0
X0 = 13.0  # boxes start right of the rotated row labels
ON_DARK = "#C9D1D9"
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


def nice(s: str) -> str:
    y, m, d = (int(x) for x in s.split("-"))
    return f"{d} {MONTHS[m - 1]} {y}"


def row_label(cv, x, y0, y1, s):
    cv.text(
        x,
        (y0 + y1) / 2,
        s,
        weight="bold",
        color=INK2,
        rotation=90,
        ha="center",
        va="center",
        rotation_mode="anchor",
    )


def stage(cv, name, x, y, w, h, head, lines, dark=False):
    """A step: bold head and note lines; dark for the two registration steps."""
    cv.box(
        name,
        x,
        y,
        w,
        h,
        fc=DARK if dark else WHITE,
        ec="none" if dark else RULE,
        lw=0.7,
        r=1.6,
    )
    cv.text(
        x + 2.0, y + 1.8, head, box=name, weight="bold", color=WHITE if dark else INK
    )
    yy = y + 6.2
    for s, col in lines:
        yy = (
            cv.para(
                x + 2.0,
                yy,
                s,
                w - 4.0,
                size="note",
                color=col or (ON_DARK if dark else INK2),
                box=name,
            )
            + 1.4
        )
    return yy


def pill(cv, name, parent, x, y, s, c, solid=True):
    w = cv.width_of(s, "note", "bold") + 3.0
    cv.box(
        name,
        x,
        y,
        w,
        4.0,
        parent=parent,
        fc=c["base"] if solid else WHITE,
        ec=c["base"],
        lw=0.7,
        r=2.0,
        z=3,
    )
    cv.text(
        x + w / 2,
        y + 2.0,
        s,
        box=name,
        size="note",
        weight="bold",
        color=WHITE if solid else c["text"],
        ha="center",
        va="center",
    )
    return x + w


def draw_all(cv, st, dsc, gr, reg, ms, sec) -> float:
    cv.text(
        L,
        3.4,
        "A two-step registration: everything was fixed before the outcomes of the four screens were opened",
        size="title",
    )
    # --- row A: before step 1 --------------------------------------------------------------------
    wA, gapA = (R - X0 - 3 * 6.0) / 4, 6.0
    yA, hA = 12.0, 21.5
    xs = [X0 + k * (wA + gapA) for k in range(4)]
    stage(
        cv,
        "A1",
        xs[0],
        yA,
        wA,
        hA,
        "Blinded pilot",
        [
            (
                f"discovery screen (K562 essential), {facts.thousands(dsc['genes'])} genes: standard errors only, which set the margin (δ = {st['delta']:g})",
                None,
            )
        ],
    )
    stage(
        cv,
        "A2",
        xs[1],
        yA,
        wA,
        hA,
        "Tests of the tests",
        [
            (
                f"{dsc['controls'][0]} to {dsc['controls'][-1]}: planted effects and placebos on the discovery screen",
                None,
            )
        ],
    )
    stage(
        cv,
        "A3",
        xs[2],
        yA,
        wA,
        hA,
        f"{dsc['amendments']} amendments",
        [("each written before the computation that it covers", None)],
    )
    stage(
        cv,
        "A4",
        xs[3],
        yA,
        wA,
        hA,
        "Step 1: rules registered",
        [
            (f"{reg['step1_tag']}, {nice(reg['step1'])}", WHITE),
            (f"Zenodo {facts.DOI[reg['step1_tag']]}", None),
        ],
        dark=True,
    )
    for k in range(3):
        cv.path(
            [(xs[k] + wA, yA + hA / 2), (xs[k + 1], yA + hA / 2)],
            start=f"A{k + 1}",
            end=f"A{k + 2}",
        )
    row_label(cv, 6.5, yA, yA + hA, "Before step 1")
    # --- row B: blinded gates, in order --------------------------------------------------------------
    gates = [
        ("G9", "gene lists", [(f"{len(gr['genes'])} lists fixed and hashed", None)]),
        ("G2", "coverage, dates", [(f"≥ {100 * gr['coverage_min']:.1f}% covered; dates match", None)]),
        ("G10", "control balance", [(f"within {100 * gr['rq2_gap_max']:.1f}% (RQ2) and {100 * gr['rq3_gap_max']:.1f}% (RQ3)", None)]),
        ("G3 · G8", "precision, power to fail", [(f"RQ2: power {gr['rq2_power']:.2f} < 0.90, estimate only", RQ[2]["text"]),
                                                 (f"RQ3: G8 holds ({100 * gr['rq3_pc8_share']:.0f}% of the margin)", RQ[3]["text"])]),
        ("G4", "precision of RQ1", [(f"d = {gr['g4_d']:g} ≤ 0.15: RQ1 stays", RQ[1]["text"])]),
        ("G7", "cells, reliability", [(f"medians {min(gr['reliability_medians'].values()):.2f} to {max(gr['reliability_medians'].values()):.2f}", None)]),
        ("$r_0$", "reference for RQ1", [(f"{min(gr['r0'].values()):.2f} to {max(gr['r0'].values()):.2f} kept if the prior were exact", None)]),
    ]  # fmt: skip
    gapB = 3.6
    wB = (R - X0 - 6 * gapB) / 7
    yB = yA + hA + 11.0
    hB = 33.0
    xb = [X0 + k * (wB + gapB) for k in range(7)]
    for k, (gid, what, lines) in enumerate(gates):
        nm = f"B{k}"
        cv.box(nm, xb[k], yB, wB, hB, fc=PANEL, ec="none", r=1.6)
        cv.text(xb[k] + 1.8, yB + 1.8, gid, box=nm, weight="bold")
        yy = (
            cv.para(
                xb[k] + 1.8, yB + 6.0, what, wB - 3.6, size="note", color=INK2, box=nm
            )
            + 1.6
        )
        for s, col in lines:
            yy = (
                cv.para(
                    xb[k] + 1.8, yy, s, wB - 3.6, size="note", color=col or INK, box=nm
                )
                + 1.0
            )
        if k < 6:
            cv.path(
                [(xb[k] + wB, yB + hB / 2), (xb[k + 1], yB + hB / 2)],
                start=nm,
                end=f"B{k + 1}",
            )
    row_label(cv, 6.5, yB, yB + hB, "Blinded gates")
    # step 1 to the first gate, through the gap between the rows
    ymid = (yA + hA + yB) / 2
    cv.path(
        [
            (xs[3] + wA / 2, yA + hA),
            (xs[3] + wA / 2, ymid),
            (xb[0] + wB / 2, ymid),
            (xb[0] + wB / 2, yB),
        ],
        start="A4",
        end="B0",
    )
    # --- row C: after step 2 ---------------------------------------------------------------------------
    yC, hC = yB + hB + 11.0, 28.0
    stage(cv, "C1", xs[0], yC, wA, hC, "Step 2: addendum", [(f"{reg['step2_tag']}, {nice(reg['step2'])}", WHITE), (f"Zenodo {facts.DOI[reg['step2_tag']]}", None),
                                                           ("gate report, code hash, input checksums", None)], dark=True)  # fmt: skip
    cv.box("C2", xs[1], yC, wA, hC, fc=WHITE, ec=RULE, lw=0.7, r=1.6)
    cv.text(xs[1] + 2.0, yC + 1.8, "Primary analysis", box="C2", weight="bold")
    yy = (
        cv.para(
            xs[1] + 2.0,
            yC + 6.2,
            f"run {nice(ms['primary_ended'])}, its results left unread",
            wA - 4.0,
            size="note",
            color=INK2,
            box="C2",
        )
        + 1.4
    )
    x = xs[1] + 2.0
    for q in (1, 3, 4):
        x = pill(cv, f"C2_rq{q}", "C2", x, yy, f"RQ{q}", RQ[q]) + 1.2
    cv.text(
        xs[1] + 2.0,
        yy + 5.6,
        f"decided at {100 * st['level']:.2f}%",
        box="C2",
        size="note",
        color=INK,
    )
    cv.text(
        xs[1] + 2.0,
        yy + 9.4,
        "RQ2: an estimate only",
        box="C2",
        size="note",
        weight="bold",
        color=RQ[2]["text"],
    )
    stage(cv, "C3", xs[2], yC, wA, hC, "Secondary plan and code", [(f"committed {nice(ms['secondary_committed'])}, before any primary result was read; lower-priority analyses dropped for time, in the registered order", None)])  # fmt: skip
    done = (
        "all completed" if sec["cut"] == 0 else f"{sec['cut']} stopped at the deadline"
    )
    stage(cv, "C4", xs[3], yC, wA, hC, "Outcomes opened", [(f"the primary results, then the {sec['items']} secondary analyses, {done}", None)])  # fmt: skip
    for k in range(3):
        cv.path(
            [(xs[k] + wA, yC + hC / 2), (xs[k + 1], yC + hC / 2)],
            start=f"C{k + 1}",
            end=f"C{k + 2}",
        )
    row_label(cv, 6.5, yC, yC + hC, "After step 2")
    ymid = (yB + hB + yC) / 2
    cv.path(
        [
            (xb[6] + wB / 2, yB + hB),
            (xb[6] + wB / 2, ymid),
            (xs[0] + wA / 2, ymid),
            (xs[0] + wA / 2, yC),
        ],
        start="B6",
        end="C1",
    )
    return yC + hC


def draw() -> Canvas:
    st, dsc, gr, reg, ms, sec = (
        facts.settings(),
        facts.discovery(),
        facts.gate_report(),
        facts.registration(),
        facts.milestones(),
        facts.secondary_status(),
    )
    import matplotlib.pyplot as plt

    probe = Canvas(PAGE_MM, 300.0)
    h = draw_all(probe, st, dsc, gr, reg, ms, sec)
    plt.close(probe.fig)
    cv = Canvas(PAGE_MM, round(h + 3.0, 1))
    draw_all(cv, st, dsc, gr, reg, ms, sec)
    return cv


if __name__ == "__main__":
    import json

    from paper.figures.style import digest

    cv = draw()
    found = cv.check()
    paths = cv.save("fig03_workflow")
    print(
        json.dumps(
            {"size_mm": [cv.w, cv.h], "check": found, "files": digest(paths)},
            indent=1,
            ensure_ascii=False,
        )
    )
