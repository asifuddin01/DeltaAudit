"""Figure 5. The benefit B and the proximity contrast theta_1 under every registered secondary analysis
that recomputes them (secondary plan, items 1, 2 and 7 to 9), beside the registered analysis.

  PYTHONPATH=src:paper/analysis .venv/bin/python -m paper.figures.fig05_proximity
"""

from paper.figures import facts
from paper.figures import forest as fo
from paper.figures.style import DARK, INK2, PAGE_MM, RQ, WHITE, Canvas

L, R = 4.0, PAGE_MM - 4.0
PITCH = 4.4
A_X, A_W = 66.0, 48.0  # benefit column
B_X, B_W = 126.0, R - 126.0  # theta_1 column
LIM_B, LIM_T = (0.0, 0.42), (-0.03, 0.105)


def items(prim) -> list:
    sec = {
        n: facts.secondary(n)
        for n in ("corum", "settings", "metrics", "predictors", "from_primary")
    }
    st, me, pr, fp = (
        sec["settings"],
        sec["metrics"],
        sec["predictors"],
        sec["from_primary"],
    )

    def pair(d):
        return {"B": fo.iv(d["B"]), "t1": fo.iv(d["theta1"])}

    left = fp["without_least_reliable_screen"]["screen_left_out"]
    groups = [
        ("Registered analysis", [{"label": "$k$ = 20, $S$ ≥ 0.1, GO clusters", "registered": True, "B": fo.iv(prim["B"]),
                                  "t1": fo.iv(prim["RQ1"])}]),
        ("Relatedness held out", [{"label": "CORUM complexes, not GO clusters", "B": "as registered", "t1": fo.iv(sec["corum"]["theta1"])}]),
        ("Neighbour average", [{"label": f"$k$ = {st[k]['k']}", **pair(st[k])} for k in ("k=5", "k=10", "k=50")]
         + [{"label": f"$S$ ≥ {st[k]['threshold']:g}", **pair(st[k])} for k in ("tau=0", "tau=0.05", "tau=0.2")]),
        ("Prior", [{"label": "terms propagated to ancestors", **pair(st["propagated"])}]),
        ("Metric", [{"label": "20 genes that change most", **pair(me["top20"])},
                    {"label": "training-mean component removed", **pair(me["component_removed"])},
                    {"label": "retrieval (0.5 at chance)", **pair(me["retrieval"])}]),
        ("Predictor", [{"label": "P1: kernel ridge", **pair(pr["P1"])}, {"label": "P2: graph-embedding ridge", **pair(pr["P2"])}]),
        ("Screens and weights", [{"label": "genes weighted by reliability", **pair(fp["reliability_weighted"])},
                                 {"label": "corrected for attenuation", **pair(fp["attenuation_corrected"])},
                                 {"label": f"without {facts.SHORT[left]}, the least reliable (pseudobulk)", **pair(fp["without_least_reliable_screen"])}]),
    ]  # fmt: skip
    return fo.rows(groups)


def draw() -> Canvas:
    import matplotlib.pyplot as plt

    prim = facts.primary()
    its = items(prim)
    data = [v for k, v in its if k == "row"]
    bs = [v["B"] for v in data if not isinstance(v["B"], str)]
    ts = [v["t1"] for v in data]
    assert all(LIM_B[0] < lo and hi < LIM_B[1] for _, lo, hi in bs) and all(
        LIM_T[0] < lo and hi < LIM_T[1] for _, lo, hi in ts
    )
    assert all(lo > 0 for _, lo, _ in bs), "the title of panel a no longer holds"
    clear = sum(lo > 0 for _, lo, _ in ts)

    def build(cv) -> float:
        y0, top = 3.0, 14.0
        cv.letter(L, y0, "a")
        cv.text(
            L + 5.0, y0 + 0.45, "The benefit holds under every analysis", size="title"
        )
        cv.letter(B_X - 4.0, y0, "b")
        cv.text(
            B_X + 1.0,
            y0 + 0.45,
            f"$\\theta_1$: {clear} of {len(ts)} intervals above 0",
            size="title",
        )
        fo.labels(cv, L + 1.0, top, PITCH, its)
        fo.column(cv, "a_ax", A_X, top, A_W, PITCH, its, "B", LIM_B, [0, 0.1, 0.2, 0.3, 0.4], DARK, "benefit $B$",
                  ref=prim["B"]["estimate"])  # fmt: skip
        fo.column(cv, "b_ax", B_X, top, B_W, PITCH, its, "t1", LIM_T, [-0.02, 0, 0.02, 0.04, 0.06, 0.08, 0.1], RQ[1]["base"],
                  r"$\theta_1 = B_{\mathrm{disjoint}} - \frac{1}{2}B_{\mathrm{random}}$", ref=prim["RQ1"]["estimate"])  # fmt: skip
        return key(cv, L + 1.0, top + PITCH * len(its) + 16.0)

    probe = Canvas(PAGE_MM, 300.0)
    h = build(probe)
    plt.close(probe.fig)
    cv = Canvas(PAGE_MM, round(h + 2.0, 1))
    build(cv)
    return cv


def key(cv, x, y) -> float:
    for kind, lab in (("reg", "registered analysis, 95% interval"), ("sec", "secondary analysis, 95% interval"),
                      ("ref", "registered value")):  # fmt: skip
        if kind == "ref":
            cv.ax.plot(
                [x, x], [y - 1.4, y + 1.4], color=INK2, lw=0.7, ls=(0, (2.2, 1.6))
            )
            cv.zone((x - 0.4, y - 1.4, x + 0.4, y + 1.4), f"key_{kind}")
            tx = x + 2.2
        else:
            reg = kind == "reg"
            cv.ax.plot(
                [x, x + 6.0],
                [y, y],
                color=INK2,
                lw=2.4 if reg else 1.4,
                solid_capstyle="butt",
            )
            cv.ax.plot(
                [x + 3.0],
                [y],
                marker="o",
                ms=4.4 if reg else 3.4,
                color=WHITE if reg else INK2,
                mec=INK2,
                mew=1.2 if reg else 0.4,
            )
            cv.zone((x, y - 1.0, x + 6.0, y + 1.0), f"key_{kind}")
            tx = x + 7.6
        cv.text(tx, y, lab, size="note", color=INK2, va="center")
        x = tx + cv.width_of(lab, "note") + 6.0
    return y + 3.0


if __name__ == "__main__":
    import json

    from paper.figures.style import digest

    cv = draw()
    found = cv.check()
    paths = cv.save("fig05_proximity")
    print(
        json.dumps(
            {"size_mm": [cv.w, cv.h], "check": found, "files": digest(paths)},
            indent=1,
            ensure_ascii=False,
        )
    )
