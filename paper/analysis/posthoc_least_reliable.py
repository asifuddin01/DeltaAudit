"""Post hoc, not registered (written 2026-12-13, after the secondary results were read).

The secondary plan pools every estimate without "the least reliable screen (the lowest median
reliability of G7)". Its code ranks the screens by the pseudobulk estimate, which the plan uses for
every screen, and leaves out K562 genome-wide. G7 as registered takes the split-half correlation where
single cells exist (HepG2, Jurkat), and by that measure Jurkat is the least reliable. This script
reproduces the registered version with the secondary code (a check of the plumbing) and computes the
same estimates without Jurkat. Nothing registered changes; the output is labelled post hoc.

  PYTHONPATH=src:paper/analysis .venv/bin/python paper/analysis/posthoc_least_reliable.py
"""

import json
import time

import confirmatory as cf
import gates as gt
import secondary as s2


def without(ctx, left: str) -> dict:
    """The pooled estimates of the registered item 1 (secondary plan), without one screen."""
    S, names, scored, labs = s2.view(ctx)
    per, status = ctx["per"], ctx["status"]
    rq2 = [n for n in names if n in status["rq2_screens"]]
    d1 = {
        n: per[n]["b_cd"][scored[n]] - 0.5 * per[n]["b_rnd"][scored[n]] for n in names
    }
    bf = {n: per[n]["b_full"][scored[n]] for n in names}
    rest = [n for n in names if n != left]
    return {
        "screen_left_out": left,
        "theta1": s2.pool(d1, rest, labs),
        "B": s2.pool(bf, rest, labs),
        "theta2": cf.equivalence(
            "RQ2", [n for n in rq2 if n != left], per, scored, labs, False
        ),
        "theta3": cf.equivalence("RQ3", rest, per, scored, labs, False),
        "theta4": s2.theta4_of(ctx, rest, s2.design(ctx)),
    }


def same(a, b, tol=1e-9) -> bool:
    """Equal JSON-like values, numbers within tol."""
    if isinstance(a, dict) and isinstance(b, dict):
        return a.keys() == b.keys() and all(same(a[k], b[k], tol) for k in a)
    if isinstance(a, list | tuple) and isinstance(b, list | tuple):
        return len(a) == len(b) and all(
            same(x, y, tol) for x, y in zip(a, b, strict=True)
        )
    if isinstance(a, int | float) and isinstance(b, int | float):
        return abs(float(a) - float(b)) <= tol
    return a == b


def main() -> None:
    t0 = time.time()
    ctx = s2.real_context()
    print(f"context loaded ({time.time() - t0:.0f} s)", flush=True)
    g7 = json.loads((gt.OUT / "G7.json").read_text())
    registered_g7 = {
        n: g7[n].get("split_half", g7[n]["reliability_from_pseudobulk"])[1] for n in g7
    }
    worst = min(registered_g7, key=registered_g7.get)
    stored = json.loads((cf.OUT / "secondary" / "from_primary.json").read_text())[
        "without_least_reliable_screen"
    ]
    again = without(ctx, stored["screen_left_out"])
    keys = ("theta1", "B", "theta2", "theta3", "theta4")
    check = {
        k: same(cf.jsonable(again[k]), stored[k], tol=2e-6) for k in keys
    }  # stored rounded to six decimals
    out = {
        "posthoc": True,
        "written": "2026-12-13, after the secondary results were read; not in the registered plan",
        "rule_of_the_secondary_plan": {"screen_left_out": stored["screen_left_out"], "median_reliability": stored["median_reliability"],
                                       "measure": "pseudobulk estimate, every screen"},  # fmt: skip
        "rule_of_G7_as_registered": {"screen_left_out": worst, "median_reliability": registered_g7,
                                     "measure": "split-half where single cells exist, pseudobulk estimate elsewhere"},  # fmt: skip
        "registered_version_reproduced": check,
        "without": without(ctx, worst),
        "seconds": round(time.time() - t0),
    }
    path = cf.OUT / "secondary" / "posthoc_least_reliable.json"
    path.write_text(json.dumps(cf.jsonable(out), indent=1, sort_keys=True) + "\n")
    print(
        json.dumps(
            {"left_out": worst, "reproduced": check, "file": str(path)}, indent=1
        ),
        flush=True,
    )


if __name__ == "__main__":
    main()
