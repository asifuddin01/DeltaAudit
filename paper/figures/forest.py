"""Forest panels shared by the robustness figures: estimates with their 95% intervals, one row per
analysis, under group headers, with the row labels drawn once on the canvas."""

from matplotlib.patches import Rectangle

from paper.figures.style import FAINT, INK, INK2, WHITE


def rows(groups) -> list:
    """[(header, [row, ...]), ...] as one list of ("header", text) and ("row", row) items."""
    out = []
    for header, items in groups:
        out.append(("header", header))
        out += [("row", r) for r in items]
    return out


def labels(cv, x, top, pitch, items, indent=2.6):
    """The row labels: group headers in bold, analyses under them; the registered one in bold."""
    for i, (kind, v) in enumerate(items):
        yy = top + pitch * (i + 0.5)
        if kind == "header":
            cv.text(x, yy, v, weight="bold", color=INK, va="center")
        else:
            cv.text(
                x + indent,
                yy,
                v["label"],
                color=INK,
                weight="bold" if v.get("registered") else "normal",
                va="center",
            )


def column(
    cv,
    name,
    x,
    top,
    w,
    pitch,
    items,
    key,
    lim,
    ticks,
    color,
    xlabel,
    ref=None,
    band=None,
    fmt=None,
):
    """One column of intervals: row[key] = (estimate, lo, hi), or a string written in place of an
    interval. `ref` draws a dashed line at the registered value, `band` the margin ±band.
    """
    n = len(items)
    ax = cv.axes(name, x, top, w, pitch * n)
    for i, (kind, v) in enumerate(items):
        if kind != "row" or key not in v:
            continue
        val = v[key]
        if isinstance(
            val, str
        ):  # written left of the registered value's line, or of zero
            stop = ref if ref is not None else (0.0 if lim[0] < 0 < lim[1] else lim[1])
            ax.text(
                (lim[0] + stop) / 2,
                i,
                val,
                fontsize=7,
                color=INK2,
                ha="center",
                va="center",
            )
            continue
        est, lo, hi = val
        if band is not None and not v.get("noband"):
            ax.add_patch(
                Rectangle(
                    (-band, i - 0.34), 2 * band, 0.68, fc=FAINT, ec="none", zorder=0
                )
            )
        reg = bool(v.get("registered"))
        ax.plot(
            [lo, hi],
            [i, i],
            color=color,
            lw=2.4 if reg else 1.4,
            solid_capstyle="butt",
            zorder=3,
        )
        ax.plot([est], [i], marker="o", ms=4.4 if reg else 3.4, color=WHITE if reg else color, mec=color, mew=1.2 if reg else 0.4,
                zorder=4)  # fmt: skip
    ax.axvline(0, color=INK2, lw=0.6, zorder=1)
    if ref is not None:
        ax.axvline(ref, color=color, lw=0.7, ls=(0, (2.2, 1.6)), zorder=1)
    ax.set_ylim(n - 0.5, -0.5)
    ax.set_yticks([])
    ax.spines["left"].set_visible(False)
    ax.set_xlim(*lim)
    ax.set_xticks(ticks)
    ax.set_xticklabels([(fmt or _num)(t) for t in ticks])
    ax.set_xlabel(xlabel)
    return ax


def _num(t: float) -> str:
    return "0" if t == 0 else f"{t:g}".replace("-", "−")


def iv(d: dict, est="estimate", ci="ci95") -> tuple:
    """(estimate, lo, hi) of a result entry."""
    return (d[est], *d[ci])


def calibrated(d: dict) -> tuple:
    """(estimate, lo, hi) of a calibrated RQ2 or RQ3 contrast, with its widened interval."""
    c = d["calibrated"]
    return (c["estimate"], *c["ci95_widened"])
