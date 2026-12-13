"""The visual identity of the paper's figures, and the canvas that the diagrams are drawn on.

One typeface (Arial, so that the SVG files keep editable text on any system), three sizes by role
(9 pt titles, 8 pt labels, 7 pt notes) and bold 10 pt panel letters; one Okabe-Ito hue per research
question, used for every mark of that question in every figure; vermillion for the held-out
knockdown and nothing else; a dark slate for the measured quantity, the benefit.

Every box, text, glyph and connector is registered on the canvas, so that check() can show that no
text overlaps another text, a box border, a glyph or a connector, that no connector crosses a box or a
glyph, and that nothing leaves the page.
"""

import hashlib
import math
from pathlib import Path

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt  # noqa: E402
from matplotlib.patches import FancyArrowPatch, FancyBboxPatch  # noqa: E402
from matplotlib.path import Path as MPath  # noqa: E402

OUT = Path("paper/figures/out")
CHECK = OUT / "check"  # working PNGs for looking at a figure; not a deliverable
MM = 1 / 25.4  # inches per millimetre
PAGE_MM = 183.0  # full page width (7.2 in)
COLUMN_MM = 89.0

INK = "#1B1F23"  # text, 16:1 on white
INK2 = "#56606A"  # secondary text, 6.4:1 on white, 5.9:1 on PANEL
RULE = "#C4CBD2"  # frames and thin connectors
LINE = "#6B7580"  # connectors that carry the flow
FAINT = "#E3E7EB"  # empty cells, grids
PANEL = "#F4F6F8"  # stage backgrounds
WHITE = "#FFFFFF"
DARK = "#25313D"  # the measured quantity (benefit) and its marks
HELD = "#D55E00"  # the held-out knockdown only
GENE = "#4E5A66"  # a training gene, an annotation that is kept
MUTED = "#A3ACB5"  # the relabelled (null) prior and other context marks
SOFT = "#CFD6DD"  # light fills of context marks

# one hue per research question (Okabe-Ito); `text` reaches 4.5:1 on white and on `tint`
RQ = {
    1: {"name": "Proximity", "base": "#0072B2", "text": "#005A8C", "tint": "#E4EFF7"},
    2: {"name": "Time", "base": "#E69F00", "text": "#875800", "tint": "#FBF0DC"},
    3: {"name": "Evidence", "base": "#009E73", "text": "#006B4E", "tint": "#DEF2EA"},
    4: {"name": "Attention", "base": "#CC79A7", "text": "#983F71", "tint": "#F7E7F0"},
    5: {
        "name": "Consequences",
        "base": "#56B4E9",
        "text": "#1F6A93",
        "tint": "#E6F4FC",
    },
}
SIZE = {"title": 9.0, "body": 8.0, "note": 7.0}
SCRIPT = 0.75  # sub- and superscripts at 3/4 of their base size: 6 pt on the 8-pt body (matplotlib uses 0.7)
CAP = 0.716  # cap height of Arial, in em: headings in a row share a baseline, placed from it
PNG_DPI = 600  # the raster deliverable
LETTER = 10.0
FONT = "Arial"


def setup() -> None:
    """rcParams of every figure: editable text in SVG, embedded TrueType in PDF, Arial for text and
    mathematics; sub- and superscripts at SCRIPT of their base, so that none is below 6 pt where its
    base is the body size."""
    import matplotlib._mathtext as mathtext

    mathtext.SHRINK_FACTOR = SCRIPT
    plt.rcParams.update(
        {
            "font.family": "sans-serif",
            "font.sans-serif": [FONT, "Helvetica", "DejaVu Sans"],
            "font.size": SIZE["body"],
            "mathtext.fontset": "custom",
            "mathtext.rm": FONT,
            "mathtext.it": f"{FONT}:italic",
            "mathtext.bf": f"{FONT}:bold",
            "mathtext.sf": FONT,
            "mathtext.fallback": "stixsans",
            "svg.fonttype": "none",
            "svg.hashsalt": "deltaaudit",
            "pdf.fonttype": 42,
            "ps.fonttype": 42,
            "axes.linewidth": 0.6,
            "axes.edgecolor": INK2,
            "axes.labelcolor": INK,
            "axes.titlesize": SIZE["title"],
            "axes.titleweight": "normal",
            "axes.titlelocation": "left",
            "axes.labelsize": SIZE["body"],
            "xtick.labelsize": SIZE["note"],
            "ytick.labelsize": SIZE["note"],
            "xtick.color": INK2,
            "ytick.color": INK2,
            "xtick.labelcolor": INK2,
            "ytick.labelcolor": INK2,
            "xtick.direction": "out",
            "ytick.direction": "out",
            "xtick.major.width": 0.6,
            "ytick.major.width": 0.6,
            "xtick.major.size": 2.5,
            "ytick.major.size": 2.5,
            "axes.spines.top": False,
            "axes.spines.right": False,
            "legend.frameon": False,
            "legend.fontsize": SIZE["note"],
            "savefig.bbox": "standard",
            "savefig.facecolor": WHITE,
            "figure.facecolor": WHITE,
        }
    )


# --- rectangles in millimetres: (x0, y0, x1, y1), y down -------------------------------------
def inflate(r, d):
    return (r[0] - d, r[1] - d, r[2] + d, r[3] + d)


def intersects(a, b) -> bool:
    return a[0] < b[2] and a[2] > b[0] and a[1] < b[3] and a[3] > b[1]


def contains(outer, inner, tol=1e-6) -> bool:
    return outer[0] <= inner[0] + tol and outer[1] <= inner[1] + tol and outer[2] >= inner[2] - tol and outer[3] >= inner[3] - tol  # fmt: skip


def inside(p, r) -> bool:
    return r[0] < p[0] < r[2] and r[1] < p[1] < r[3]


def _segments_cross(p1, p2, p3, p4) -> bool:
    def orient(a, b, c):
        v = (b[0] - a[0]) * (c[1] - a[1]) - (b[1] - a[1]) * (c[0] - a[0])
        return 0 if abs(v) < 1e-9 else (1 if v > 0 else -1)

    o1, o2, o3, o4 = (
        orient(p1, p2, p3),
        orient(p1, p2, p4),
        orient(p3, p4, p1),
        orient(p3, p4, p2),
    )
    return o1 * o2 < 0 and o3 * o4 < 0


class Canvas:
    """A figure in millimetres with y pointing down, as in a drawing program."""

    def __init__(self, w_mm: float, h_mm: float):
        setup()
        self.w, self.h = w_mm, h_mm
        self.fig = plt.figure(figsize=(w_mm * MM, h_mm * MM))
        self.ax = self.fig.add_axes((0, 0, 1, 1))
        self.ax.set_xlim(0, w_mm)
        self.ax.set_ylim(h_mm, 0)
        self.ax.axis("off")
        self.boxes: dict = {}  # name -> {"rect", "parent", "flush"}
        self.texts: list = []  # {"artist", "box", "group"}
        self.paths: list = []  # {"pts", "start", "end", "name"}
        self.zones: list = []  # {"rect", "name", "box"}
        self.axs: list = (
            []
        )  # {"ax", "name"}: data panels, whose texts and extent are checked too
        self._rend = None
        self._n = 0

    def _id(self, prefix: str) -> str:
        self._n += 1
        return f"{prefix}{self._n}"

    # --- primitives ---------------------------------------------------------------------------
    def box(self, name, x, y, w, h, parent=None, fc=WHITE, ec=RULE, lw=0.6, r=1.2, z=1, ls="-",
            flush=False, register=True, alpha=1.0):  # fmt: skip
        """A rounded rectangle; registered boxes take part in check()."""
        p = FancyBboxPatch((x, y), w, h, boxstyle=f"round,pad=0,rounding_size={r}", fc=fc, ec=ec, lw=lw, ls=ls,
                           zorder=z, joinstyle="round", alpha=alpha)  # fmt: skip
        p.set_gid(name)
        self.ax.add_patch(p)
        rect = (x, y, x + w, y + h)
        if register:
            assert name not in self.boxes, name
            self.boxes[name] = {"rect": rect, "parent": parent, "flush": flush}
        return rect

    def text(self, x, y, s, box=None, size="body", color=INK, weight="normal", ha="left", va="top",
             style="normal", group=None, z=6, linespacing=1.2, name=None, **kw):  # fmt: skip
        t = self.ax.text(x, y, s, fontsize=SIZE.get(size, size), color=color, weight=weight, ha=ha, va=va,
                         style=style, zorder=z, linespacing=linespacing, **kw)  # fmt: skip
        t.set_gid(name or self._id("text"))
        self.texts.append({"artist": t, "box": box, "group": group})
        return t

    def rich(self, x, y, segments, box=None, size="note", va="top", ha="left"):
        """One line in segments of their own colour and weight: [(text, colour, weight), ...]."""
        widths = [self.width_of(s, size, wt) for s, _, wt in segments]
        total = sum(widths)
        cx = x - (total / 2 if ha == "center" else total if ha == "right" else 0)
        group = self._id("rich")
        for (s, color, wt), w in zip(segments, widths, strict=True):
            self.text(
                cx, y, s, box=box, size=size, color=color, weight=wt, va=va, group=group
            )
            cx += w
        return total

    def path(
        self,
        pts,
        start=None,
        end=None,
        color=LINE,
        lw=0.8,
        head=True,
        z=4,
        ls="-",
        name=None,
    ):
        """A connector through the points (orthogonal routing is the caller's), with an arrow head at
        the last point when head is True. start and end name the boxes that it leaves and enters.
        """
        codes = [MPath.MOVETO] + [MPath.LINETO] * (len(pts) - 1)
        style = "-|>,head_length=0.36,head_width=0.2" if head else "-"
        a = FancyArrowPatch(path=MPath(pts, codes), arrowstyle=style, color=color, lw=lw, ls=ls, zorder=z,
                            mutation_scale=10, shrinkA=0, shrinkB=0, joinstyle="miter", capstyle="butt")  # fmt: skip
        a.set_gid(name or self._id("arrow"))
        self.ax.add_patch(a)
        self.paths.append(
            {
                "pts": [tuple(p) for p in pts],
                "start": start,
                "end": end,
                "name": a.get_gid(),
            }
        )
        return a

    def zone(self, rect, name, box=None):
        """A glyph's area: no text may enter it and no connector may cross it."""
        self.zones.append({"rect": tuple(rect), "name": name, "box": box})
        return rect

    def axes(self, name, x, y, w, h):
        """A data panel whose plotting area is the rectangle (x, y, w, h) in millimetres. Its tick labels,
        axis labels and texts take part in check(), and its whole extent counts as a glyph.
        """
        ax = self.fig.add_axes(
            (x / self.w, 1 - (y + h) / self.h, w / self.w, h / self.h)
        )
        ax.set_gid(name)
        self.axs.append({"ax": ax, "name": name})
        return ax

    def baseline(self, y_top, size="body") -> float:
        """The baseline of a line whose capitals start at y_top."""
        return y_top + CAP * SIZE.get(size, size) * 25.4 / 72

    def letter(self, x, y, s):
        return self.text(x, y, s, size=LETTER, weight="bold", name=f"letter_{s}")

    # --- measured text ------------------------------------------------------------------------
    def _renderer(self):
        if self._rend is None:
            self.fig.canvas.draw()
            self._rend = self.fig.canvas.get_renderer()
        return self._rend

    def _mm(self, bb):
        (x0, y0), (x1, y1) = self.ax.transData.inverted().transform(
            [[bb.x0, bb.y0], [bb.x1, bb.y1]]
        )
        return min(x0, x1), min(y0, y1), max(x0, x1), max(y0, y1)

    def size_of(
        self, s, size="body", weight="normal", style="normal"
    ) -> tuple[float, float]:
        """Width and height in millimetres of a string as it will be drawn."""
        t = self.ax.text(
            0, 0, s, fontsize=SIZE.get(size, size), weight=weight, style=style
        )
        r = self._mm(t.get_window_extent(self._renderer()))
        t.remove()
        return r[2] - r[0], r[3] - r[1]

    def width_of(self, s, size="body", weight="normal") -> float:
        """Width of a string, trailing and leading spaces counted."""
        core = s.strip(" ")
        n_sp = len(s) - len(core)
        sp = self.size_of("a a", size, weight)[0] - self.size_of("aa", size, weight)[0]
        return (self.size_of(core, size, weight)[0] if core else 0.0) + n_sp * sp

    def wrap(self, s, width, size="body", weight="normal") -> str:
        """Lines no wider than `width` mm, keeping the string's own line breaks."""
        out = []
        for para in s.split("\n"):
            line = ""
            for word in para.split(" "):
                trial = f"{line} {word}".strip()
                if line and self.size_of(trial, size, weight)[0] > width:
                    out.append(line)
                    line = word
                else:
                    line = trial
            out.append(line)
        return "\n".join(out)

    def para(
        self,
        x,
        y,
        s,
        width,
        size="body",
        weight="normal",
        color=INK,
        box=None,
        caps=False,
        **kw,
    ):
        """Wrapped text from (x, y) down; returns the y of its bottom. With caps, y is where its capitals
        start and every line sits on its own baseline (see lines)."""
        text = self.wrap(s, width, size, weight)
        if caps:
            return self.lines(
                x, y, text, size=size, weight=weight, color=color, box=box, **kw
            )
        self.text(x, y, text, box=box, size=size, weight=weight, color=color, **kw)
        return y + self.size_of(text, size, weight)[1]

    def lines(
        self, x, y, s, size="body", weight="normal", color=INK, box=None, ha="left", z=6
    ) -> float:
        """Text whose first capitals start at y, one artist per line on its own baseline at matplotlib's
        line pitch, so that blocks side by side line up whatever letters (or mathematics) they hold.
        (A multi-line artist aligned at "baseline" would hang from its last line.) Returns the y of the
        block's bottom."""
        pitch = (
            self.size_of("A\nA", size, weight)[1] - self.size_of("A", size, weight)[1]
        )
        b0, group = self.baseline(y, size), self._id("lines")
        for i, row in enumerate(s.split("\n")):
            if row.strip():
                self.text(x, b0 + i * pitch, row, box=box, size=size, weight=weight, color=color, ha=ha, va="baseline",
                          group=group, z=z)  # fmt: skip
        return y + self.size_of(s, size, weight)[1]

    # --- the check ----------------------------------------------------------------------------
    def _ancestors(self, name):
        out = []
        while name is not None:
            out.append(name)
            name = self.boxes[name]["parent"]
        return out

    def check(self, gap=0.45, pad=0.6, box_gap=0.9, margin=0.8) -> dict:
        """Everything that would make the figure look crowded or broken, as a dict of lists (empty:
        nothing found)."""
        self.fig.canvas.draw()
        rend = self.fig.canvas.get_renderer()
        T, owner, zones = [], {}, list(self.zones)
        for t in self.texts:
            if t["artist"].get_text().strip():
                T.append(
                    (
                        t["artist"].get_gid(),
                        self._mm(t["artist"].get_window_extent(rend)),
                        t["box"],
                        t["group"],
                    )
                )
        for a in self.axs:
            ax = a["ax"]
            arts = [
                *ax.texts,
                ax.xaxis.label,
                ax.yaxis.label,
                ax.title,
                *ax.get_xticklabels(),
                *ax.get_yticklabels(),
            ]
            if ax.get_legend() is not None:
                arts += list(ax.get_legend().get_texts())
            for k, t in enumerate(arts):
                if t.get_visible() and t.get_text().strip():
                    gid = f"{a['name']}:{k}"
                    t.set_gid(gid)
                    T.append((gid, self._mm(t.get_window_extent(rend)), None, None))
                    owner[gid] = a["name"]
            zones.append(
                {
                    "rect": self._mm(ax.get_tightbbox(rend)),
                    "name": a["name"],
                    "box": None,
                }
            )
        out: dict = {k: [] for k in ("off_page", "text_text", "text_box", "text_outside_its_box", "text_glyph",
                                     "box_box", "glyph_box", "glyph_glyph", "path_text", "path_box", "path_glyph",
                                     "path_path")}  # fmt: skip
        page = (margin, margin, self.w - margin, self.h - margin)
        labels = {
            t["artist"].get_gid(): t["artist"].get_text()[:28] for t in self.texts
        }
        for a in self.axs:
            for t in [
                *a["ax"].texts,
                a["ax"].xaxis.label,
                a["ax"].yaxis.label,
                a["ax"].title,
                *a["ax"].get_xticklabels(),
                *a["ax"].get_yticklabels(),
            ]:
                if t.get_gid() in owner:
                    labels[t.get_gid()] = f"{a['name']}: {t.get_text()[:24]}"
            if a["ax"].get_legend() is not None:
                for t in a["ax"].get_legend().get_texts():
                    if t.get_gid() in owner:
                        labels[t.get_gid()] = f"{a['name']}: {t.get_text()[:24]}"
        for name, r, *_ in T:
            if not contains(page, r):
                out["off_page"].append(labels[name])
        for name, b in self.boxes.items():
            if not contains(page, b["rect"]):
                out["off_page"].append(name)
        # text against text
        for i in range(len(T)):
            for j in range(i + 1, len(T)):
                if T[i][3] is not None and T[i][3] == T[j][3]:
                    continue
                if intersects(inflate(T[i][1], gap / 2), inflate(T[j][1], gap / 2)):
                    out["text_text"].append((labels[T[i][0]], labels[T[j][0]]))
        # text against boxes and glyphs
        for name, r, box, _ in T:
            if box is not None and not contains(
                inflate(self.boxes[box]["rect"], -pad), r
            ):
                out["text_outside_its_box"].append((labels[name], box))
            for bname, b in self.boxes.items():
                if contains(inflate(b["rect"], -pad), r):
                    continue
                if intersects(inflate(b["rect"], gap), r):
                    out["text_box"].append((labels[name], bname))
            for z in zones:
                if owner.get(name) == z["name"]:
                    continue
                if intersects(inflate(z["rect"], gap), r):
                    out["text_glyph"].append((labels[name], z["name"]))
        # boxes against boxes: nested inside their ancestors, apart from everything else
        names = list(self.boxes)
        for i in range(len(names)):
            for j in range(i + 1, len(names)):
                a, b = names[i], names[j]
                ra, rb = self.boxes[a]["rect"], self.boxes[b]["rect"]
                if a in self._ancestors(b) or b in self._ancestors(a):
                    outer, inner, child = (
                        (ra, rb, b) if a in self._ancestors(b) else (rb, ra, a)
                    )
                    p = 0.0 if self.boxes[child]["flush"] else pad
                    if not contains(inflate(outer, -p), inner):
                        out["box_box"].append((a, b, "not inside"))
                elif intersects(inflate(ra, box_gap / 2), inflate(rb, box_gap / 2)):
                    out["box_box"].append((a, b, "touch"))
        # glyphs against boxes and each other
        for z in zones:
            for bname, b in self.boxes.items():
                if z["box"] is not None and bname in self._ancestors(z["box"]):
                    if not contains(inflate(b["rect"], -pad), z["rect"]):
                        out["glyph_box"].append((z["name"], bname, "not inside"))
                elif intersects(inflate(b["rect"], gap), z["rect"]):
                    out["glyph_box"].append((z["name"], bname, "touch"))
        for i in range(len(zones)):
            for j in range(i + 1, len(zones)):
                if intersects(
                    inflate(zones[i]["rect"], gap / 2),
                    inflate(zones[j]["rect"], gap / 2),
                ):
                    out["glyph_glyph"].append((zones[i]["name"], zones[j]["name"]))
        # connectors
        for p in self.paths:
            pts = _sample(p["pts"], 0.12)
            ends = (p["pts"][0], p["pts"][-1])
            interior = [
                q
                for q in pts
                if min(math.dist(q, ends[0]), math.dist(q, ends[1])) > 0.5
            ]
            for name, r, *_ in T:
                if any(inside(q, inflate(r, gap)) for q in pts):
                    out["path_text"].append((p["name"], labels[name]))
            for z in zones:
                if any(inside(q, inflate(z["rect"], 0.3)) for q in interior):
                    out["path_glyph"].append((p["name"], z["name"]))
            for bname, b in self.boxes.items():
                flags = {inside(q, b["rect"]) for q in interior}
                if bname in (p["start"], p["end"]):
                    if True in flags:
                        out["path_box"].append(
                            (p["name"], bname, "enters its own end box")
                        )
                elif len(flags) > 1:
                    out["path_box"].append((p["name"], bname, "crosses"))
        for i in range(len(self.paths)):
            for j in range(i + 1, len(self.paths)):
                a, b = self.paths[i]["pts"], self.paths[j]["pts"]
                if any(_segments_cross(a[k], a[k + 1], b[m], b[m + 1]) for k in range(len(a) - 1) for m in range(len(b) - 1)):  # fmt: skip
                    out["path_path"].append(
                        (self.paths[i]["name"], self.paths[j]["name"])
                    )
        return {k: v for k, v in out.items() if v}

    # --- saving ------------------------------------------------------------------------------
    def save(self, name: str) -> list[Path]:
        """The deliverables, SVG (editable text), PDF (embedded fonts) and a PNG at PNG_DPI, at the
        canvas's exact size, and a 300-dpi PNG under out/check/ for looking at the figure.
        """
        OUT.mkdir(parents=True, exist_ok=True)
        CHECK.mkdir(parents=True, exist_ok=True)
        paths = []
        for ext in ("svg", "pdf", "png"):
            p = OUT / f"{name}.{ext}"
            self.fig.savefig(
                p, metadata=_metadata(ext), **({"dpi": PNG_DPI} if ext == "png" else {})
            )
            paths.append(p)
        self.fig.savefig(CHECK / f"{name}.png", dpi=300, metadata=_metadata("png"))
        return paths


def _sample(pts, step):
    out = []
    for (x0, y0), (x1, y1) in zip(pts[:-1], pts[1:], strict=True):
        n = max(int(math.dist((x0, y0), (x1, y1)) / step), 1)
        out += [(x0 + (x1 - x0) * k / n, y0 + (y1 - y0) * k / n) for k in range(n + 1)]
    return out


def _metadata(ext: str) -> dict:
    if ext == "svg":
        return {"Creator": "paper/figures (matplotlib)", "Date": None}
    if ext == "pdf":
        return {"Creator": "paper/figures (matplotlib)", "CreationDate": None}
    return {"Software": "paper/figures (matplotlib)"}


def digest(paths) -> dict:
    return {
        str(p): hashlib.sha256(Path(p).read_bytes()).hexdigest()[:12] for p in paths
    }
