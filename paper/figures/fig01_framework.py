"""Figure 1. The architecture of the study: (a) the benefit of a knowledge prior, measured for each
held-out knockdown of four CRISPRi screens against relabelled copies of the prior; (b) the four
interventions on its provenance, each a contrast of the benefit B against a matched control; (c) the
inference, fixed before any outcome was opened.

  PYTHONPATH=src:paper/analysis .venv/bin/python -m paper.figures.fig01_framework
"""

import numpy as np

from paper.figures import facts
from paper.figures import glyphs as g
from paper.figures.style import (
    DARK,
    GENE,
    HELD,
    INK,
    INK2,
    LINE,
    MUTED,
    PAGE_MM,
    PANEL,
    RQ,
    RULE,
    WHITE,
    Canvas,
)

L, R = 4.0, PAGE_MM - 4.0
HELD_TEXT = "#B34700"  # vermillion text, 5.5:1 on white
ON_DARK = "#C9D1D9"  # secondary text on the dark benefit block, 8:1
FRAMES = {
    "prior": (30.0, 26.0),
    "sim": (61.5, 22.0),
    "na": (89.0, 30.0),
    "skill": (124.5, 25.0),
}
BENEFIT = (155.0, 24.0)
CARD_GAP = 4.0
CARD_W = (R - L - 3 * CARD_GAP) / 4
C_CARD_W = (R - L - 2 * CARD_GAP) / 3  # the three cards of panel c
PILL_H = 5.2


def card_x(k: int) -> float:
    return L + k * (CARD_W + CARD_GAP)


def title(cv, y, letter, s):
    cv.letter(L, y, letter)
    cv.text(L + 5.0, y + 0.45, s, size="title")


# --- a: the benefit ---------------------------------------------------------------------------------
def panel_a(cv, st, sc, y0) -> tuple[float, float]:
    title(
        cv,
        y0,
        "a",
        "The benefit of a knowledge prior, measured for every held-out knockdown",
    )
    top = y0 + 8.5
    heads = {"prior": ("Prior", "genes × GO terms"),
             "sim": ("Similarity", "Jaccard index"),
             "na": ("Neighbour average", f"$k$ = {st['k']} most similar training genes, $S$ ≥ {st['tau']:g}"),
             "skill": ("Skill", "correlation with observed change")}  # fmt: skip
    bottoms = []
    for key, (fx, fw) in FRAMES.items():
        head, note = heads[key]
        cv.text(
            fx + 1.8,
            cv.baseline(top + 1.5),
            head,
            box=f"a_{key}",
            weight="bold",
            va="baseline",
        )
        bottoms.append(
            cv.para(
                fx + 1.8,
                top + 5.6,
                note,
                fw - 3.6,
                size="note",
                color=INK2,
                box=f"a_{key}",
                caps=True,
            )
        )
    r1 = max(bottoms) + 1.6  # top of row 1
    row_h, row_gap = 17.0, 5.0
    r2 = r1 + row_h + row_gap
    bottom = r2 + row_h + 1.8
    for key, (fx, fw) in FRAMES.items():
        cv.box(f"a_{key}", fx, top, fw, bottom - top, fc=PANEL, ec="none", r=1.6, z=0)
    yc = (r1 + row_h / 2, r2 + row_h / 2)

    # row labels
    for k, (lab, note, col) in enumerate((("GO prior $A$", "terms annotated to each gene", DARK),
                                          ("Relabelled\nprior $A^{\\pi}$", f"gene labels permuted within annotation-count quintiles, {st['nulls']} draws", INK2))):  # fmt: skip
        y = (r1, r2)[k] + 0.6
        cv.text(L, y, lab, weight="bold", color=col)
        cv.para(
            L,
            y + cv.size_of(lab, "body", "bold")[1] + 1.2,
            note,
            23.0,
            size="note",
            color=INK2,
        )

    A, S = g.example()
    Ap, Sp = g.example(g.EXAMPLE_PERM)
    held, cell = g.EXAMPLE_HELD, 1.9
    for k, (AA, SS, col) in enumerate(((A, S, GENE), (Ap, Sp, MUTED))):
        rt = (r1, r2)[k]
        # prior
        fx, fw = FRAMES["prior"]
        mw, mh = AA.shape[1] * cell, AA.shape[0] * cell
        g.term_matrix(
            cv,
            f"a_prior{k}",
            "a_prior",
            fx + (fw - mw) / 2,
            rt + (row_h - mh) / 2,
            AA,
            cell,
            on=col,
            held=held,
        )
        # similarity
        fx, fw = FRAMES["sim"]
        n = len(SS)
        g.heatmap(cv, f"a_sim{k}", "a_sim", fx + (fw - n * cell) / 2, rt + (row_h - n * cell) / 2, SS, cell,
                  hi=DARK if k == 0 else MUTED, held=held)  # fmt: skip
        # neighbour average
        fx, fw = FRAMES["na"]
        w = g.neighbours(SS, held, 3, st["tau"])
        cx = fx + 8.6
        g.star(
            cv,
            f"a_na{k}",
            "a_na",
            cx,
            yc[k],
            5.7,
            w,
            held,
            edge=DARK if k == 0 else MUTED,
            node=col,
        )
        if k == 0:
            cv.text(
                cx + 8.2,
                yc[k] - 0.4,
                "held-out\ngene i",
                box="a_na",
                size="note",
                color=HELD_TEXT,
                va="center",
            )
        # skill
        fx, fw = FRAMES["skill"]
        rng = np.random.default_rng(11 + k)
        xs = rng.uniform(0.05, 0.95, 13)
        ys = (
            np.clip(0.08 + 0.84 * xs + rng.normal(0, 0.07, 13), 0.03, 0.97)
            if k == 0
            else rng.uniform(0.05, 0.95, 13)
        )
        sw, sh = 12.0, 10.0
        sx = fx + (fw - sw) / 2
        g.scatter(
            cv,
            f"a_skill{k}",
            "a_skill",
            sx,
            rt + 0.6,
            sw,
            sh,
            list(zip(xs, ys, strict=True)),
            DARK if k == 0 else MUTED,
        )
        lab = r"$s_i(A)$" if k == 0 else r"$s_i(A^{\pi})$"
        cv.text(
            fx + fw / 2,
            rt + 0.6 + sh + 1.3,
            lab,
            box="a_skill",
            ha="center",
            color=INK if k == 0 else INK2,
        )

    # connectors along each row
    order = list(FRAMES)
    for k in range(2):
        for a, b in zip(order[:-1], order[1:], strict=True):
            x0 = FRAMES[a][0] + FRAMES[a][1]
            cv.path(
                [(x0, yc[k]), (FRAMES[b][0], yc[k])],
                start=f"a_{a}",
                end=f"a_{b}",
                color=DARK if k == 0 else MUTED,
            )

    # the benefit
    bx, bw = BENEFIT
    by0, by1 = yc[0] - 8.5, yc[1] + 10.5
    cv.box("a_benefit", bx, by0, bw, by1 - by0, fc=DARK, ec="none", r=1.8, z=1)
    fx = FRAMES["skill"][0] + FRAMES["skill"][1]
    for k in range(2):
        cv.path(
            [(fx, yc[k]), (bx, yc[k])],
            start="a_skill",
            end="a_benefit",
            color=DARK if k == 0 else MUTED,
        )
        sign(cv, bx + 2.2, yc[k], minus=k == 1)
    cv.text(bx + 2.4, cv.baseline(by0 + 2.0, "title"), "Benefit", box="a_benefit", size="title", weight="bold", color=WHITE,
            va="baseline")  # fmt: skip
    cv.text(bx + 2.4, by0 + 12.0, r"$b_i = s_i(A)$", box="a_benefit", color=WHITE)
    cv.text(
        bx + 2.4,
        by0 + 16.2,
        r"$\quad\ -\ \overline{s}_i(A^{\pi})$",
        box="a_benefit",
        color=WHITE,
    )
    cv.text(
        bx + 2.4,
        by0 + 21.4,
        f"$\\overline{{s}}$: mean over {st['nulls']}\nrelabellings",
        box="a_benefit",
        size="note",
        color=ON_DARK,
    )
    cv.text(
        bx + 2.4,
        yc[1] + 3.0,
        "$B$: mean over the\nscreen's genes",
        box="a_benefit",
        size="note",
        color=ON_DARK,
    )

    # the responses
    band_top = bottom + 7.5
    band_x0, band_x1 = FRAMES["prior"][0], FRAMES["skill"][0] + FRAMES["skill"][1]
    cv.text(
        band_x0 + 1.8,
        cv.baseline(band_top + 1.6),
        "Perturb-seq responses $y$",
        box="a_resp",
        weight="bold",
        va="baseline",
    )
    yb = cv.para(band_x0 + 1.8, band_top + 5.7, "expression change after each knockdown, in four CRISPRi screens", 52.0,
                 size="note", color=INK2, box="a_resp")  # fmt: skip
    segs = [("Knockdowns:  ", INK2, "normal")]
    for j, s in enumerate(sc):
        n = facts.thousands(s["genes"]) + (
            ""
            if s["scored"] == s["genes"]
            else f" ({facts.thousands(s['scored'])} scored)"
        )
        segs += [("  \u00b7  ", INK2, "normal")] * (j > 0) + [
            (s["short"], INK, "bold"),
            (f" {n}", INK2, "normal"),
        ]
    ys = yb + 1.4
    cv.rich(
        band_x0 + 1.8,
        cv.baseline(ys, "note"),
        segs,
        box="a_resp",
        size="note",
        va="baseline",
    )
    band_h = ys + cv.size_of("Ag", "note")[1] + 1.4 - band_top
    cv.box(
        "a_resp", band_x0, band_top, band_x1 - band_x0, band_h, fc=WHITE, ec=RULE, r=1.6
    )
    rng = np.random.default_rng(5)
    base = rng.normal(0, 1, 12)
    na_mid = FRAMES["na"][0] + FRAMES["na"][1] / 2
    pw, gap = 12 * 0.62, 1.6
    x = na_mid - (3 * pw + 2 * gap) / 2
    for k in range(3):
        g.profile(
            cv,
            f"a_prof{k}",
            "a_resp",
            x + k * (pw + gap),
            band_top + 2.6,
            base + rng.normal(0, 0.6, 12),
            0.62,
            7.2,
            GENE,
        )
    sk_mid = FRAMES["skill"][0] + FRAMES["skill"][1] / 2
    g.profile(
        cv,
        "a_prof_held",
        "a_resp",
        sk_mid - pw / 2,
        band_top + 2.6,
        base + rng.normal(0, 0.5, 12),
        0.62,
        7.2,
        HELD,
    )
    for xm, lab, col in (
        (na_mid, "training genes", INK2),
        (sk_mid, "observed for i", HELD_TEXT),
    ):
        cv.path(
            [(xm, band_top), (xm, bottom)],
            start="a_resp",
            end=f"a_{'na' if xm == na_mid else 'skill'}",
            color=LINE,
        )
        cv.text(
            xm + 1.4, (band_top + bottom) / 2, lab, size="note", color=col, va="center"
        )
    return band_top + band_h, by1


def sign(cv, x, y, minus: bool, r=1.45):
    """A + or a - in a disc where a skill enters the benefit block: the relabelled prior's is subtracted."""
    cv.box(f"a_sign{int(minus)}", x - r, y - r, 2 * r, 2 * r, fc=MUTED if minus else WHITE, ec="none", r=r, z=3,
           register=False)  # fmt: skip
    cv.ax.plot(
        [x - 0.78, x + 0.78],
        [y, y],
        color=DARK,
        lw=1.1,
        solid_capstyle="butt",
        zorder=4,
    )
    if not minus:
        cv.ax.plot(
            [x, x],
            [y - 0.78, y + 0.78],
            color=DARK,
            lw=1.1,
            solid_capstyle="butt",
            zorder=4,
        )


# --- b: the four interventions --------------------------------------------------------------------
def rq2_graphs():
    """Six genes by seven terms: early pairs, and two late blocks (one paper on three genes, one pair)."""
    A = np.zeros((6, 7), int)
    for r, c in [(0, 0), (0, 2), (1, 0), (1, 1), (1, 4), (2, 1), (2, 3), (3, 2), (3, 3), (4, 1), (4, 4), (5, 3), (5, 6), (0, 5), (2, 5), (3, 5), (4, 6)]:  # fmt: skip
        A[r, c] = 1
    late = [(0, 5), (2, 5), (3, 5), (4, 6)]
    matched = [
        (1, 1),
        (2, 1),
        (4, 1),
        (5, 3),
    ]  # early blocks of the same sizes: one term on three genes, one pair
    return A, late, matched


def rq3_graphs():
    A = np.zeros((6, 7), int)
    for r, c in [(0, 0), (0, 2), (0, 4), (1, 1), (1, 3), (2, 0), (2, 5), (2, 6), (3, 1), (3, 2), (4, 0), (4, 3), (4, 5), (5, 4), (5, 6), (1, 6)]:  # fmt: skip
        A[r, c] = 1
    evid = [
        (0, 4),
        (2, 6),
        (4, 5),
    ]  # pairs supported only by phenotype or genetic-interaction rows
    matched = [(0, 0), (2, 0), (4, 3)]  # per gene, another term of similar frequency
    return A, evid, matched


def panel_b(cv, st, gr, y0, from_y) -> float:
    title(
        cv,
        y0,
        "b",
        "Four interventions on the provenance of the benefit, each against a matched control",
    )
    bus = y0 + 8.4
    top = bus + 3.6
    q = {1: "Does it survive with no relatives in training?",
         2: "Is it carried by knowledge added after the screen?",
         3: "Is it carried by phenotype and interaction evidence?",
         4: "Does it grow with how much a gene is studied?"}  # fmt: skip
    states = {1: ("GO clusters\nheld out", "control:\nrandom folds"),
              2: ("late pairs\nremoved", "control: early\npairs removed"),
              3: ("evidence\nremoved", "control: other\nterms removed"),
              4: None}  # fmt: skip
    est = {1: r"$\theta_1 = B_{\mathrm{disjoint}} - \frac{1}{2}B_{\mathrm{random}}$",
           2: r"$\theta_2 = B_{\mathrm{restricted}} - B_{\mathrm{control}}$",
           3: r"$\theta_3 = B_{\mathrm{restricted}} - B_{\mathrm{control}}$",
           4: r"$\theta_4 = \beta_x\,(x_{90} - x_{10})$"}  # fmt: skip
    hyp = {1: r"H1: $\theta_1 < 0$", 2: r"H2: $|\theta_2| < \delta B$", 3: r"H3: $|\theta_3| < \delta B$", 4: r"two-sided: $\theta_4 \neq 0$"}  # fmt: skip
    if not gr[
        "rq2_in"
    ]:  # RQ2 left the confirmatory family at gate G3: no hypothesis is tested
        hyp[2] = "estimate only (gate G3)"
    # layout measured from the longest question
    qh = max(cv.size_of(cv.wrap(q[k], CARD_W - 4.0, "body"), "body")[1] for k in q)
    head_h, gy = 6.4, None
    gy = top + head_h + 2.2 + qh + 3.0  # glyph top
    glyph_h = 12.6
    lab_y = gy + glyph_h + 1.6
    lab_h = cv.size_of("a\nb", "note")[1]
    est_y = lab_y + lab_h + 3.2
    hyp_y = est_y + 5.6
    bottom = hyp_y + PILL_H + 2.2
    for k in range(1, 5):
        c, x0, nm = RQ[k], card_x(k - 1), f"b_rq{k}"
        cv.box(nm, x0, top, CARD_W, bottom - top, fc=WHITE, ec=c["tint"], lw=1.0, r=1.6)
        cv.box(
            f"{nm}_head",
            x0,
            top,
            CARD_W,
            head_h,
            parent=nm,
            fc=c["tint"],
            ec="none",
            r=1.6,
            z=2,
            flush=True,
        )
        cv.box(
            f"{nm}_bar",
            x0,
            top,
            1.4,
            head_h,
            parent=f"{nm}_head",
            fc=c["base"],
            ec="none",
            r=0.7,
            z=3,
            flush=True,
        )
        cv.rich(x0 + 3.0, cv.baseline(top + (head_h - cv.baseline(0, "title")) / 2, "title"),
                [(f"RQ{k}", c["text"], "bold"), (f"  {c['name']}", INK, "bold")], box=f"{nm}_head", size="title", va="baseline")  # fmt: skip
        cv.para(
            x0 + 2.0,
            top + head_h + 2.2,
            q[k],
            CARD_W - 4.0,
            size="body",
            box=nm,
            caps=True,
        )
        glyph(cv, k, x0, gy, glyph_h, nm, st)
        if states[k]:
            for j, s in enumerate(states[k]):
                cx = x0 + CARD_W * (0.27 if j == 0 else 0.73)
                cv.lines(
                    cx,
                    lab_y,
                    s,
                    box=nm,
                    size="note",
                    color=c["text"] if j == 0 else INK2,
                    ha="center",
                )
        else:
            cv.lines(x0 + CARD_W / 2, lab_y, "$x$: GO terms, log scale;\nslope adjusted for covariates", box=nm, size="note",
                     color=INK2, ha="center")  # fmt: skip
        cv.text(x0 + 2.0, cv.baseline(est_y), est[k], box=nm, va="baseline")
        out = k == 2 and not gr["rq2_in"]
        wt = "normal" if out else "bold"
        tw = cv.width_of(hyp[k], "body", wt) + 3.6
        cv.box(f"{nm}_hyp", x0 + 2.0, hyp_y, tw, PILL_H, parent=nm, fc=WHITE if out else c["tint"], ec=c["base"] if out else "none",
               lw=0.6, ls=(0, (2.2, 1.4)) if out else "-", r=PILL_H / 2, z=2)  # fmt: skip
        cv.text(x0 + 2.0 + tw / 2, cv.baseline(hyp_y + (PILL_H - cv.baseline(0)) / 2), hyp[k], box=f"{nm}_hyp", size="body",
                weight=wt, color=c["text"], ha="center", va="baseline")  # fmt: skip
    # B, from the benefit block, into every card
    xs = [card_x(k) + CARD_W / 2 for k in range(4)]
    cv.path(
        [(xs[3], from_y), (xs[3], top)], start="a_benefit", end="b_rq4_head", color=DARK
    )
    cv.path([(xs[3], bus), (xs[0], bus)], color=DARK, head=False)
    for k in range(3):
        cv.path([(xs[k], bus), (xs[k], top)], end=f"b_rq{k + 1}_head", color=DARK)
    cv.text(
        xs[3] - 2.0,
        y0 - 4.0,
        "$B$ recomputed under each intervention",
        size="note",
        color=INK2,
        ha="right",
        va="center",
    )
    return bottom


def glyph(cv, k, x0, gy, gh, nm, st):
    c = RQ[k]
    if k == 1:
        disj = [["a", "a", "b", "b"], ["b", "a", "a", "b"], ["f", "f", "f", "f"], ["a", "b", "b", "a"], ["b", "a", "b", "a"]]  # fmt: skip
        rand = [["f", "a", "b", "a"], ["b", "f", "a", "b"], ["a", "b", "f", "a"], ["b", "a", "b", "f"], ["a", "b", "a", "b"]]  # fmt: skip
        fw = 16.6
        for j, content in enumerate((disj, rand)):
            cx = x0 + CARD_W * (0.27 if j == 0 else 0.73)
            g.folds(
                cv,
                f"{nm}_g{j}",
                nm,
                cx - fw / 2,
                gy + 1.8,
                fw,
                gh - 3.6,
                content,
                focal=c["base"],
            )
    elif k in (2, 3):
        A, special, matched = rq2_graphs() if k == 2 else rq3_graphs()
        cell = gh / A.shape[0]
        mw = A.shape[1] * cell
        colors = {p: c["base"] for p in special}
        for j in range(2):
            cx = x0 + CARD_W * (0.27 if j == 0 else 0.73)
            if j == 0:
                AA = A.copy()
                for p in special:
                    AA[p] = 0
                g.term_matrix(
                    cv,
                    f"{nm}_g{j}",
                    nm,
                    cx - mw / 2,
                    gy,
                    AA,
                    cell,
                    colors=colors,
                    removed={p: c["base"] for p in special},
                )
            else:
                AA = A.copy()
                for p in matched:
                    AA[p] = 0
                g.term_matrix(
                    cv,
                    f"{nm}_g{j}",
                    nm,
                    cx - mw / 2,
                    gy,
                    AA,
                    cell,
                    colors=colors,
                    removed={p: GENE for p in matched},
                )
    else:
        rng = np.random.default_rng(7)
        xs = rng.uniform(0.04, 0.96, 20)
        ys = np.clip(0.22 + 0.4 * xs + rng.normal(0, 0.13, 20), 0.04, 0.96)
        w, h = 24.0, gh - 1.0
        sx = x0 + (CARD_W - w) / 2 + 2.0
        g.scatter(cv, f"{nm}_g0", nm, sx, gy + 0.5, w, h, list(zip(xs, ys, strict=True)), MUTED, line=((0.0, 0.2), (1.0, 0.64)), line_color=c["text"])  # fmt: skip
        cv.text(sx - 1.2, gy + 0.5, "$b_i$", box=nm, color=INK2, ha="right")
        cv.text(sx + w + 1.2, gy + gh - 0.5, "$x_i$", box=nm, color=INK2, va="bottom")


# --- c: inference ------------------------------------------------------------------------------------
def panel_c(cv, st, y0) -> float:
    title(cv, y0, "c", "Inference, fixed before any outcome was opened")
    top = y0 + 8.5
    head = ["Cluster bootstrap", "Placebo calibration", "Simultaneous decision"]
    notes = [f"{facts.short(st['boot'])} draws of GO clusters, the same draw in every screen",
             f"RQ2, RQ3: {st['placebos']} placebo restrictions built from papers that are not restricted; mean subtracted, spread added",
             f"{100 * st['level']:.2f}% intervals; margin $\\pm\\delta B$, $\\delta$ = {st['delta']:g}"]  # fmt: skip
    icon_h, icon_y = 10.2, top + 6.4
    note_y = icon_y + icon_h + 2.6
    nh = max(cv.size_of(cv.wrap(n, C_CARD_W - 4.0, "note"), "note")[1] for n in notes)
    bottom = note_y + nh + 2.2
    for k in range(3):
        x0, nm = L + k * (C_CARD_W + CARD_GAP), f"c_{k}"
        cv.box(nm, x0, top, C_CARD_W, bottom - top, fc=PANEL, ec="none", r=1.6)
        cv.text(
            x0 + 2.0,
            cv.baseline(top + 1.6),
            head[k],
            box=nm,
            weight="bold",
            va="baseline",
        )
        if k == 0:
            g.clusters(
                cv,
                f"{nm}_g",
                nm,
                x0 + 3.0,
                icon_y + (icon_h - 4.2) / 2 - 1.4,
                [4, 2, 6, 3, 1],
                highlight=2,
                label="drawn twice",
            )
        elif k == 1:
            g.histogram(
                cv,
                f"{nm}_g",
                nm,
                x0 + 3.0,
                icon_y,
                20.0,
                icon_h,
                [1, 2, 4, 6, 7, 5, 3, 1],
                mark=0.83,
            )
        else:
            g.intervals(cv, f"{nm}_g", nm, x0 + 3.0, icon_y, 16.0, [(0.38, 0.5, 0.62, DARK), (0.04, 0.14, 0.26, DARK), (0.18, 0.37, 0.56, MUTED)],
                        (0.3, 0.7), row_h=3.4)  # fmt: skip
            for j, lab in enumerate(("equivalent", "beyond margin", "undecided")):
                cv.text(
                    x0 + 20.6,
                    icon_y + 3.4 * (j + 0.5),
                    lab,
                    box=nm,
                    size="note",
                    color=INK2,
                    va="center",
                )
        cv.para(
            x0 + 2.0,
            note_y,
            notes[k],
            C_CARD_W - 4.0,
            size="note",
            color=INK2,
            box=nm,
            caps=True,
        )
    return bottom


def draw() -> Canvas:
    import matplotlib.pyplot as plt

    st, sc, gr = facts.settings(), facts.screens(), facts.gate_report()

    def build(cv) -> float:
        y, benefit_bottom = panel_a(cv, st, sc, 3.0)
        y = panel_b(cv, st, gr, y + 8.0, benefit_bottom)
        return panel_c(cv, st, y + 8.0)

    probe = Canvas(
        PAGE_MM, 300.0
    )  # measure first, then draw at the height that the content needs
    h = build(probe)
    plt.close(probe.fig)
    cv = Canvas(PAGE_MM, round(h + 3.5, 1))
    build(cv)
    return cv


if __name__ == "__main__":
    import json

    from paper.figures.style import digest

    cv = draw()
    found = cv.check()
    paths = cv.save("fig01_framework")
    print(
        json.dumps(
            {"size_mm": [cv.w, cv.h], "check": found, "files": digest(paths)},
            indent=1,
            ensure_ascii=False,
        )
    )
