"""Figure 7. Attention. (a) The between-gene contrast theta_4 under every registered secondary version
that recomputes it (secondary plan, items 1, 5 and 7 to 9); (b) within a gene, the change in benefit
when a held-out gene keeps only some of its terms (item 6), at the registered threshold and at none;
(c) the share of those genes left without a neighbour, which fall back to the training mean.

  PYTHONPATH=src:paper/analysis .venv/bin/python -m paper.figures.fig07_attention
"""

import numpy as np

from paper.figures import facts
from paper.figures import forest as fo
from paper.figures.style import INK2, PAGE_MM, RQ, WHITE, Canvas

L, R = 4.0, PAGE_MM - 4.0
PITCH = 4.2
LEFT_W = 96.0  # panel a
LAB_W = 47.0
LIM = (-0.09, 0.13)
C = RQ[4]


def items(prim) -> list:
    fp, cd, st, me, pr = (
        facts.secondary(n)
        for n in (
            "from_primary",
            "cluster_disjoint",
            "settings",
            "metrics",
            "predictors",
        )
    )
    rq4, left = fp["RQ4"], fp["without_least_reliable_screen"]
    groups = [
        ("Registered test", [{"label": "adjusted for three covariates", "registered": True, "t": fo.iv(prim["RQ4"])}]),
        ("Adjustment", [{"label": "unadjusted", "t": fo.iv(rq4["unadjusted"])},
                        {"label": "also adjusted for closeness", "t": fo.iv(rq4["adjusted_also_for_closeness"])},
                        {"label": "terms counted before the screen", "t": fo.iv(rq4["x_counted_in_pre_screen_release"])}]),
        ("Folds and screens", [{"label": "cluster-disjoint folds", "t": fo.iv(cd["theta4"])},
                               {"label": f"without {facts.SHORT[left['screen_left_out']]}", "t": fo.iv(left["theta4"])}]),
        ("Neighbour average, prior", [{"label": f"$k$ = {st[k]['k']}", "t": fo.iv(st[k]["theta4"])} for k in ("k=5", "k=10", "k=50")]
         + [{"label": f"$S$ ≥ {st[k]['threshold']:g}", "t": fo.iv(st[k]["theta4"])} for k in ("tau=0", "tau=0.05", "tau=0.2")]
         + [{"label": "terms propagated", "t": fo.iv(st["propagated"]["theta4"])}]),
        ("Metric", [{"label": "20 genes that change most", "t": fo.iv(me["top20"]["theta4"])},
                    {"label": "training-mean component removed", "t": fo.iv(me["component_removed"]["theta4"])},
                    {"label": "retrieval", "t": fo.iv(me["retrieval"]["theta4"])}]),
        ("Predictor", [{"label": "P1: kernel ridge", "t": fo.iv(pr["P1"]["theta4"])},
                       {"label": "P2: graph-embedding ridge", "t": fo.iv(pr["P2"]["theta4"])}]),
    ]  # fmt: skip
    return fo.rows(groups)


def thinning() -> dict:
    """Per threshold: levels, pooled change with 95% interval, and the share of the compared genes (scored
    genes with more terms than the level, summed over screens, as averages over the fold repeats) that
    fall back to the training mean. The item's `fallback_thinned` counts every scored gene, so the share is
    taken from its per-gene arrays, over the compared genes only; a gene's terms are those of x.
    """
    th = facts.secondary("thinning")
    genes = {s: facts.per_gene(s) for s in facts.SCREENS}
    terms = {s: np.rint(np.exp2(g["x"]) - 1).astype(int) for s, g in genes.items()}
    out = {}
    for key in ("tau=0.1", "tau=0"):
        d = th[key]
        tau = float(key.split("=")[1])
        levels = sorted(int(k) for k in d if k.isdigit())
        est = np.array([d[str(n)]["estimate"] for n in levels])
        ci = np.array([d[str(n)]["ci95"] for n in levels])
        arr = {}
        for s in facts.SCREENS:
            with np.load(facts.SECONDARY / f"thinning_{s}_tau{tau:g}.npz") as z:
                arr[s] = {k: z[k] for k in z.files}
        fb = []
        for n in levels:
            num = den = 0.0
            for s in facts.SCREENS:
                m = genes[s]["scored"] & (terms[s] > n)
                assert int(m.sum()) == d[str(n)]["genes_compared"][s], (
                    key,
                    n,
                    s,
                )  # the genes that the item compared
                assert np.isclose(
                    arr[s][f"fallback_{n}"][genes[s]["scored"]].sum(),
                    d[str(n)]["fallback_thinned"][s],
                )
                num += float(arr[s][f"fallback_{n}"][m].sum())
                den += float(m.sum())
            fb.append(num / den)
        out[key] = {
            "levels": levels,
            "est": est,
            "ci": ci,
            "fallback": np.array(fb),
            "tau": tau,
        }
    assert out["tau=0.1"]["levels"] == out["tau=0"]["levels"]
    return out


def panel_b(cv, x0, w, y0, th) -> float:
    assert all(
        (v["ci"][:, 1] < 0).all() for v in th.values()
    ), "the title of panel b no longer holds"
    cv.letter(x0, y0, "b")
    cv.text(
        x0 + 5.0,
        y0 + 0.45,
        "Within a gene, fewer terms lower the benefit",
        size="title",
    )
    top, h = y0 + 10.0, 56.0
    ax = cv.axes("b_ax", x0 + 13.0, top, w - 24.0, h)
    styles = {"tau=0.1": (C["base"], "-", "o"), "tau=0": (INK2, (0, (3.0, 1.6)), "s")}
    for key, v in th.items():
        col, ls, mk = styles[key]
        ax.fill_between(
            v["levels"],
            v["ci"][:, 0],
            v["ci"][:, 1],
            color=col,
            alpha=0.16,
            lw=0,
            zorder=1,
        )
        ax.plot(v["levels"], v["est"], color=col, lw=1.3, ls=ls, marker=mk, ms=3.6, mfc=col, mec=WHITE, mew=0.4, zorder=3,
                label=f"$S$ ≥ {v['tau']:g}" + (", registered" if key == "tau=0.1" else ""))  # fmt: skip
    ax.legend(
        loc="lower right",
        fontsize=7,
        handlelength=2.6,
        borderaxespad=0.4,
        labelcolor=INK2,
    )
    ax.axhline(0, color=INK2, lw=0.6, zorder=0)
    ax.set_xscale("log", base=2)
    lv = th["tau=0.1"]["levels"]
    ax.set_xticks(lv)
    ax.set_xticklabels([str(n) for n in lv])
    ax.minorticks_off()
    ax.set_xlim(lv[0] / 1.9, lv[-1] * 1.25)
    ax.set_ylim(-0.26, 0.02)
    ax.set_yticks([-0.25, -0.2, -0.15, -0.1, -0.05, 0])
    ax.set_yticklabels(["−0.25", "−0.2", "−0.15", "−0.1", "−0.05", "0"])
    ax.set_ylabel("benefit, thinned − full")
    ax.tick_params(axis="x", labelbottom=False)
    return top + h


def panel_c(cv, x0, w, y0, th) -> float:
    top, h = y0 + 3.0, 30.0
    ax = cv.axes("c_ax", x0 + 13.0, top, w - 24.0, h)
    styles = {"tau=0.1": (C["base"], "-", "o"), "tau=0": (INK2, (0, (3.0, 1.6)), "s")}
    for key, v in th.items():
        col, ls, mk = styles[key]
        ax.plot(
            v["levels"],
            100 * v["fallback"],
            color=col,
            lw=1.1,
            ls=ls,
            marker=mk,
            ms=3.2,
            mfc=col,
            mec=WHITE,
            mew=0.4,
            zorder=3,
        )
    ax.set_xscale("log", base=2)
    lv = th["tau=0.1"]["levels"]
    ax.set_xticks(lv)
    ax.set_xticklabels([str(n) for n in lv])
    ax.minorticks_off()
    ax.set_xlim(lv[0] / 1.9, lv[-1] * 1.25)
    ax.set_ylim(0, 45)
    ax.set_yticks([0, 20, 40])
    ax.set_ylabel("no neighbour (%)")
    ax.set_xlabel("terms kept by the held-out gene")
    cv.letter(x0, y0 - 0.5, "c")
    return top + h + 10.0


def draw() -> Canvas:
    import matplotlib.pyplot as plt

    prim = facts.primary()
    its = items(prim)
    ts = [v["t"] for k, v in its if k == "row"]
    assert all(LIM[0] < lo and hi < LIM[1] for _, lo, hi in ts)
    clear = sum(lo > 0 or hi < 0 for _, lo, hi in ts)
    th = thinning()

    def build(cv) -> float:
        y0 = 3.0
        cv.letter(L, y0, "a")
        cv.text(
            L + 5.0,
            y0 + 0.45,
            f"$\\theta_4$: {clear} of {len(ts)} intervals exclude 0",
            size="title",
        )
        top = y0 + 10.0
        fo.labels(cv, L + 1.0, top, PITCH, its)
        fo.column(cv, "a_ax", L + LAB_W + 3.0, top, LEFT_W - LAB_W - 3.0, PITCH, its, "t", LIM, [-0.05, 0, 0.05, 0.1], C["base"],
                  r"$\theta_4 = \beta_x\,(x_{90} - x_{10})$")  # fmt: skip
        ya = top + PITCH * len(its) + 10.0
        xb = L + LEFT_W + 8.0
        yb = panel_b(cv, xb, R - xb, y0, th)
        yc = panel_c(cv, xb, R - xb, yb + 4.0, th)
        return max(ya, yc)

    probe = Canvas(PAGE_MM, 300.0)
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
    paths = cv.save("fig07_attention")
    print(
        json.dumps(
            {"size_mm": [cv.w, cv.h], "check": found, "files": digest(paths)},
            indent=1,
            ensure_ascii=False,
        )
    )
