"""Schematic glyphs of the diagrams, drawn in millimetres on a style.Canvas. Each registers its area
as a zone, which no text may enter and no connector may cross. They are icons of the design, not data:
no glyph shows a measured value. The prior, similarity and neighbour glyphs of Figure 1 are computed
from one small example prior, so that they agree with each other."""

import math

import numpy as np
from matplotlib.colors import to_hex, to_rgb
from matplotlib.patches import Circle, FancyBboxPatch, Rectangle

from paper.figures.style import DARK, FAINT, GENE, HELD, INK2, MUTED, RULE, WHITE

DASH = (0, (1.3, 0.9))


def mix(a, b, t: float) -> str:
    """The colour a fraction t of the way from a to b."""
    ca, cb = np.array(to_rgb(a)), np.array(to_rgb(b))
    return to_hex(ca + (cb - ca) * float(np.clip(t, 0, 1)))


def _square(cv, x, y, s, fc, ec="none", lw=0.5, ls="-", z=3):
    cv.ax.add_patch(FancyBboxPatch((x, y), s, s, boxstyle=f"round,pad=0,rounding_size={s * 0.2}", fc=fc, ec=ec,
                                   lw=lw, ls=ls, zorder=z))  # fmt: skip


# --- the example prior of Figure 1 ----------------------------------------------------------------
# eight knocked-down genes, nine GO terms; gene 4 is held out; every gene has three terms, so that the
# relabelling (a permutation within one annotation-count stratum) keeps the number of terms per gene
EXAMPLE_TERMS = [
    {0, 1, 8},
    {0, 1, 2},
    {1, 2, 4},
    {3, 4, 7},
    {3, 4, 5},
    {0, 4, 5},
    {6, 7, 8},
    {2, 6, 8},
]
EXAMPLE_HELD = 4
EXAMPLE_PERM = [5, 7, 0, 6, 1, 2, 4, 3]  # gene i receives the terms of gene PERM[i]


def example(perm=None) -> tuple[np.ndarray, np.ndarray]:
    """Incidence matrix (genes x terms) and Jaccard similarity (zero diagonal) of the example prior,
    or of its relabelled copy."""
    sets = EXAMPLE_TERMS if perm is None else [EXAMPLE_TERMS[j] for j in perm]
    A = np.zeros((len(sets), 9), int)
    for i, s in enumerate(sets):
        A[i, sorted(s)] = 1
    S = np.array([[len(a & b) / len(a | b) if i != j else 0.0 for j, b in enumerate(sets)] for i, a in enumerate(sets)])  # fmt: skip
    return A, S


def neighbours(S: np.ndarray, held: int, k: int, tau: float) -> np.ndarray:
    """Weights of the neighbour average for the held-out gene: its k most similar other genes with
    similarity at least tau (ties by index), zero elsewhere."""
    s = S[held].copy()
    s[held] = -1
    order = sorted(range(len(s)), key=lambda j: (-s[j], j))
    w = np.zeros(len(s))
    for j in order[:k]:
        if s[j] >= tau:
            w[j] = s[j]
    return w


# --- glyphs ---------------------------------------------------------------------------------------
def term_matrix(
    cv, name, box, x, y, A, cell, on=GENE, held=None, colors=None, removed=None
):
    """Genes (rows) by terms (columns): a square per annotation, coloured `on`, or colors[(r, c)];
    the held-out gene's in vermillion; removed[(r, c)]: a dashed outline in that colour.
    """
    n, m = A.shape
    cv.ax.add_patch(
        Rectangle((x, y), m * cell, n * cell, fc=WHITE, ec=RULE, lw=0.5, zorder=2)
    )
    s, colors, removed = cell * 0.7, colors or {}, removed or {}
    off = (cell - s) / 2
    for r in range(n):
        for c in range(m):
            cx, cy = x + c * cell + off, y + r * cell + off
            if A[r, c]:
                _square(cv, cx, cy, s, colors.get((r, c), HELD if r == held else on))
            elif (r, c) in removed:
                _square(
                    cv,
                    cx + 0.15,
                    cy + 0.15,
                    s - 0.3,
                    WHITE,
                    ec=removed[(r, c)],
                    lw=0.6,
                    ls=DASH,
                )
            else:
                cv.ax.add_patch(
                    Circle(
                        (cx + s / 2, cy + s / 2),
                        s * 0.08,
                        fc=FAINT,
                        ec="none",
                        zorder=2,
                    )
                )
    return cv.zone((x, y, x + m * cell, y + n * cell), name, box)


def heatmap(cv, name, box, x, y, S, cell, hi=DARK, held=None):
    """A similarity matrix as squares from white to `hi` (scaled to the largest value), diagonal
    empty; the held-out gene's row framed in vermillion."""
    n, top = len(S), float(S.max()) or 1.0
    cv.ax.add_patch(
        Rectangle((x, y), n * cell, n * cell, fc=WHITE, ec=RULE, lw=0.5, zorder=2)
    )
    for i in range(n):
        for j in range(n):
            if i != j and S[i, j] > 0:
                cv.ax.add_patch(Rectangle((x + j * cell, y + i * cell), cell, cell, fc=mix(WHITE, hi, 0.12 + 0.88 * S[i, j] / top),
                                          ec=WHITE, lw=0.35, zorder=3))  # fmt: skip
    if held is not None:
        cv.ax.add_patch(
            Rectangle(
                (x, y + held * cell),
                n * cell,
                cell,
                fc="none",
                ec=HELD,
                lw=0.8,
                zorder=4,
            )
        )
    return cv.zone((x, y, x + n * cell, y + n * cell), name, box)


def star(cv, name, box, cx, cy, radius, weights, held, edge=DARK, node=GENE):
    """The held-out knockdown (centre) and the other genes on a circle; an edge, its width following
    the weight, to each gene that the neighbour average uses; hollow nodes for the others.
    """
    others = [j for j in range(len(weights)) if j != held]
    top = max(weights.max(), 1e-9)
    for k, j in enumerate(others):
        a = math.radians(90 - 360 * k / len(others))
        px, py = cx + radius * math.cos(a), cy - radius * math.sin(a)
        if weights[j] > 0:
            cv.ax.plot(
                [cx, px],
                [cy, py],
                color=edge,
                lw=0.5 + 1.6 * weights[j] / top,
                zorder=3,
                solid_capstyle="round",
            )
            cv.ax.add_patch(Circle((px, py), 0.85, fc=node, ec=WHITE, lw=0.4, zorder=5))
        else:
            cv.ax.add_patch(Circle((px, py), 0.7, fc=WHITE, ec=MUTED, lw=0.6, zorder=5))
    cv.ax.add_patch(Circle((cx, cy), 1.25, fc=HELD, ec=WHITE, lw=0.6, zorder=6))
    r = radius + 0.9
    return cv.zone((cx - r, cy - r, cx + r, cy + r), name, box)


def scatter(cv, name, box, x, y, w, h, pts, color, line=None, line_color=None):
    """Points (coordinates 0..1, y up) on L-shaped axes, an optional fitted line ((x0, y0), (x1, y1))."""
    cv.ax.plot(
        [x, x, x + w],
        [y, y + h, y + h],
        color=INK2,
        lw=0.5,
        zorder=3,
        solid_capstyle="butt",
    )
    for px, py in pts:
        cv.ax.add_patch(Circle((x + 0.8 + px * (w - 1.6), y + h - 0.8 - py * (h - 1.6)), 0.42, fc=color, ec=WHITE, lw=0.25, zorder=4))  # fmt: skip
    if line is not None:
        (a, b), (c, d) = line
        cv.ax.plot([x + 0.8 + a * (w - 1.6), x + 0.8 + c * (w - 1.6)], [y + h - 0.8 - b * (h - 1.6), y + h - 0.8 - d * (h - 1.6)],
                   color=line_color or color, lw=1.1, zorder=5, solid_capstyle="round")  # fmt: skip
    return cv.zone((x - 0.3, y - 0.3, x + w + 0.3, y + h + 0.3), name, box)


def profile(cv, name, box, x, y, values, bar, h, color):
    """A response profile: one bar per measured gene, up or down from a baseline."""
    top = float(np.abs(values).max())
    mid = y + h / 2
    cv.ax.plot([x, x + bar * len(values)], [mid, mid], color=RULE, lw=0.4, zorder=3)
    for i, v in enumerate(values):
        hh = (h / 2 - 0.2) * v / top
        cv.ax.add_patch(Rectangle((x + i * bar + bar * 0.15, mid - max(hh, 0)), bar * 0.7, abs(hh), fc=color, ec="none", zorder=4))  # fmt: skip
    return cv.zone((x, y, x + bar * len(values), y + h), name, box)


def folds(cv, name, box, x, y, w, h, content, focal, test=2):
    """Five folds side by side; content[f] lists each gene of fold f as 'f' (the focal GO cluster),
    'a' or 'b' (two others). The test fold is framed in vermillion."""
    n, gap = len(content), 0.7
    fw = (w - gap * (n - 1)) / n
    fill = {"f": (focal, focal), "a": (GENE, GENE), "b": (WHITE, GENE)}
    for f, genes in enumerate(content):
        fx = x + f * (fw + gap)
        cv.ax.add_patch(FancyBboxPatch((fx, y), fw, h, boxstyle="round,pad=0,rounding_size=0.5", fc=WHITE,
                                       ec=HELD if f == test else RULE, lw=0.8 if f == test else 0.5, zorder=2))  # fmt: skip
        for g, kind in enumerate(genes):
            col, row = g % 2, g // 2
            fc, ec = fill[kind]
            cv.ax.add_patch(Circle((fx + fw * (0.3 + 0.4 * col), y + h * (0.25 + 0.5 * row)), min(fw * 0.16, 0.55),
                                   fc=fc, ec=ec, lw=0.45, zorder=3))  # fmt: skip
    return cv.zone((x, y, x + w, y + h), name, box)


def clusters(
    cv, name, box, x, y, groups, highlight=None, color=DARK, pitch=1.7, label=None
):
    """Genes in GO clusters (rounded hulls, two rows); `highlight` frames one cluster in `color`, with
    `label` under it."""
    gx, h = x, 2 * pitch + 0.8
    for k, size in enumerate(groups):
        cols = math.ceil(size / 2)
        gw = cols * pitch + 0.8
        hl = k == highlight
        if hl and label:
            cv.text(
                gx + gw / 2,
                y + h + 0.9,
                label,
                box=box,
                size="note",
                color=color,
                ha="center",
            )
        cv.ax.add_patch(FancyBboxPatch((gx, y), gw, h, boxstyle="round,pad=0,rounding_size=1.2", fc=WHITE,
                                       ec=color if hl else RULE, lw=0.9 if hl else 0.5, zorder=2))  # fmt: skip
        for g in range(size):
            cv.ax.add_patch(Circle((gx + 0.4 + pitch * (g // 2) + pitch / 2, y + 0.4 + pitch * (g % 2) + pitch / 2), 0.5,
                                   fc=color if hl else GENE, ec=WHITE, lw=0.3, zorder=3))  # fmt: skip
        gx += gw + 0.8
    return cv.zone((x, y, gx - 0.8, y + h), name, box)


def histogram(cv, name, box, x, y, w, h, heights, mark, color=MUTED, mark_color=DARK):
    """Bars of a placebo distribution and one marked value (a position 0..1 along the axis)."""
    n, top = len(heights), max(heights)
    bw = w / n
    cv.ax.plot(
        [x, x + w], [y + h, y + h], color=INK2, lw=0.5, zorder=3, solid_capstyle="butt"
    )
    for i, v in enumerate(heights):
        bh = (h - 1.0) * v / top
        cv.ax.add_patch(
            Rectangle(
                (x + i * bw + 0.12, y + h - bh),
                bw - 0.24,
                bh,
                fc=color,
                ec="none",
                zorder=3,
            )
        )
    mx = x + mark * w
    cv.ax.plot(
        [mx, mx], [y, y + h], color=mark_color, lw=1.1, zorder=4, solid_capstyle="butt"
    )
    return cv.zone((x, y, x + w, y + h), name, box)


def intervals(cv, name, box, x, y, w, rows, band, color=DARK, row_h=2.4):
    """Interval bars (lo, est, hi in 0..1 along the width) on a shaded band (lo, hi) with its centre
    line: the margin of an equivalence decision."""
    h = row_h * len(rows)
    bx0, bx1 = x + band[0] * w, x + band[1] * w
    cv.ax.add_patch(Rectangle((bx0, y), bx1 - bx0, h, fc=FAINT, ec="none", zorder=2))
    mid = (bx0 + bx1) / 2
    cv.ax.plot([mid, mid], [y, y + h], color=INK2, lw=0.5, zorder=3, ls=(0, (1.5, 1.0)))
    for k, (lo, est, hi, col) in enumerate(rows):
        yy = y + row_h * (k + 0.5)
        cv.ax.plot(
            [x + lo * w, x + hi * w],
            [yy, yy],
            color=col or color,
            lw=1.3,
            zorder=4,
            solid_capstyle="round",
        )
        cv.ax.add_patch(
            Circle((x + est * w, yy), 0.6, fc=col or color, ec=WHITE, lw=0.4, zorder=5)
        )
    return cv.zone((x, y, x + w, y + h), name, box)
