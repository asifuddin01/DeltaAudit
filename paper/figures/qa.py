"""Checks of a rendered figure that the layout check cannot make: the smallest type in its SVG, and how
its colours fare under colour-vision deficiency, simulated with the matrices of Machado, Oliveira and
Fernandes (2009, IEEE TVCG 15:1291) at severity 1, on linear RGB.

  PYTHONPATH=src:paper/analysis .venv/bin/python -m paper.figures.qa fig01_framework

Prints a JSON report and writes the simulated pictures to out/check/cvd/.
"""

import itertools
import json
import math
import re
import sys

import numpy as np
from PIL import Image

from paper.figures.style import CHECK, DARK, HELD, MUTED, OUT, RQ

MACHADO = {
    "deuteranopia": [[0.367322, 0.860646, -0.227968], [0.280085, 0.672501, 0.047413], [-0.011820, 0.042940, 0.968881]],
    "protanopia": [[0.152286, 1.052583, -0.204868], [0.114503, 0.786281, 0.099216], [-0.003882, -0.048116, 1.051998]],
    "tritanopia": [[1.255528, -0.076749, -0.178779], [-0.078411, 0.930809, 0.147602], [0.004733, 0.691367, 0.303900]],
}  # fmt: skip
# colours that must stay apart wherever they meet: the question colours, the held-out gene, the benefit and the
# relabelled prior (the greys of text and context marks carry no category)
PALETTE = {**{f"RQ{k} {c['name']}": c["base"] for k, c in RQ.items()}, "held-out gene": HELD, "benefit": DARK,
           "relabelled": MUTED}  # fmt: skip
TEXT = {f"RQ{k} text": c["text"] for k, c in RQ.items()}


def rgb(hex_: str) -> np.ndarray:
    return np.array([int(hex_[i : i + 2], 16) for i in (1, 3, 5)]) / 255.0


def linear(c):
    c = np.asarray(c, float)
    return np.where(c <= 0.04045, c / 12.92, ((c + 0.055) / 1.055) ** 2.4)


def srgb(c):
    c = np.clip(c, 0.0, 1.0)
    return np.where(c <= 0.0031308, 12.92 * c, 1.055 * c ** (1 / 2.4) - 0.055)


def simulate(c, kind: str):
    """sRGB in 0..1, any shape ending in 3, as seen with the given deficiency."""
    return c if kind == "normal" else srgb(linear(c) @ np.asarray(MACHADO[kind]).T)


def lab(c) -> np.ndarray:
    m = np.array(
        [
            [0.4124564, 0.3575761, 0.1804375],
            [0.2126729, 0.7151522, 0.0721750],
            [0.0193339, 0.1191920, 0.9503041],
        ]
    )
    xyz = linear(c) @ m.T / np.array([0.95047, 1.0, 1.08883])
    f = np.where(xyz > (6 / 29) ** 3, np.cbrt(xyz), xyz / (3 * (6 / 29) ** 2) + 4 / 29)
    return np.array([116 * f[1] - 16, 500 * (f[0] - f[1]), 200 * (f[1] - f[2])])


def de2000(p, q) -> float:
    """CIEDE2000 colour difference of two CIELAB colours (Sharma, Wu and Dalal 2005)."""
    (L1, a1, b1), (L2, a2, b2) = p, q
    cb = (math.hypot(a1, b1) + math.hypot(a2, b2)) / 2
    g = 0.5 * (1 - math.sqrt(cb**7 / (cb**7 + 25**7)))
    a1p, a2p = (1 + g) * a1, (1 + g) * a2
    c1, c2 = math.hypot(a1p, b1), math.hypot(a2p, b2)
    h1 = math.degrees(math.atan2(b1, a1p)) % 360 if c1 else 0.0
    h2 = math.degrees(math.atan2(b2, a2p)) % 360 if c2 else 0.0
    dl, dc = L2 - L1, c2 - c1
    dh = (
        0.0
        if c1 * c2 == 0
        else (
            h2 - h1 - 360
            if h2 - h1 > 180
            else h2 - h1 + 360 if h2 - h1 < -180 else h2 - h1
        )
    )
    dH = 2 * math.sqrt(c1 * c2) * math.sin(math.radians(dh / 2))
    lm, cm = (L1 + L2) / 2, (c1 + c2) / 2
    if c1 * c2 == 0:
        hm = h1 + h2
    elif abs(h1 - h2) <= 180:
        hm = (h1 + h2) / 2
    else:
        hm = (h1 + h2 + 360) / 2 if h1 + h2 < 360 else (h1 + h2 - 360) / 2
    t = (1 - 0.17 * math.cos(math.radians(hm - 30)) + 0.24 * math.cos(math.radians(2 * hm))
         + 0.32 * math.cos(math.radians(3 * hm + 6)) - 0.20 * math.cos(math.radians(4 * hm - 63)))  # fmt: skip
    rt = (
        -math.sin(math.radians(60 * math.exp(-(((hm - 275) / 25) ** 2))))
        * 2
        * math.sqrt(cm**7 / (cm**7 + 25**7))
    )
    sl = 1 + 0.015 * (lm - 50) ** 2 / math.sqrt(20 + (lm - 50) ** 2)
    sc, sh = 1 + 0.045 * cm, 1 + 0.015 * cm * t
    return math.sqrt(
        (dl / sl) ** 2 + (dc / sc) ** 2 + (dH / sh) ** 2 + rt * (dc / sc) * (dH / sh)
    )


# two published test pairs of Sharma, Wu and Dalal (2005), table 1: pairs 1 and 17
assert abs(de2000((50.0, 2.6772, -79.7751), (50.0, 0.0, -82.7485)) - 2.0425) < 1e-4
assert abs(de2000((50.0, 2.5, 0.0), (73.0, 25.0, -18.0)) - 27.1492) < 1e-4


def palette_report(colours: dict) -> dict:
    out = {}
    for kind in ("normal", *MACHADO):
        labs = {n: lab(simulate(rgb(h), kind)) for n, h in colours.items()}
        pairs = sorted(
            (
                (round(de2000(labs[a], labs[b]), 1), a, b)
                for a, b in itertools.combinations(labs, 2)
            )
        )
        out[kind] = {"closest": [f"{a} / {b}: {d}" for d, a, b in pairs[:4]],
                     "rq2_rq3": round(de2000(labs[next(n for n in labs if n.startswith("RQ2"))], labs[next(n for n in labs if n.startswith("RQ3"))]), 1)}  # fmt: skip
    return out


def font_sizes(name: str) -> dict:
    """Every type size in the figure's SVG, in points (matplotlib writes 1 px per point)."""
    sizes = [
        float(v)
        for v in re.findall(
            r"font-size:\s*([\d.]+)px", (OUT / f"{name}.svg").read_text()
        )
    ]
    return {"smallest_pt": min(sizes), "sizes_pt": sorted(set(sizes))}


def pictures(name: str) -> list[str]:
    src = np.asarray(Image.open(CHECK / f"{name}.png").convert("RGB"), float) / 255.0
    (CHECK / "cvd").mkdir(parents=True, exist_ok=True)
    out = []
    for kind in MACHADO:
        sim = (simulate(src, kind) * 255 + 0.5).astype(np.uint8)
        p = CHECK / "cvd" / f"{name}_{kind}.png"
        Image.fromarray(sim).save(p)
        out.append(str(p))
    return out


if __name__ == "__main__":
    name = sys.argv[1]
    print(json.dumps({"figure": name, "type": font_sizes(name), "colours": palette_report(PALETTE),
                      "text_colours": palette_report(TEXT), "pictures": pictures(name)}, indent=1))  # fmt: skip
