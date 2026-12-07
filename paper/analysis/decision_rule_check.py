"""Family-wise error of the decision rule (section 3.8) on simulated contrasts. No study data.

Worst truths: RQ1 and RQ4 exactly at zero, RQ2 and RQ3 on the margin where their rival claims begin
(-delta * B; every contrast is restricted minus control, section 3.8), so that any decision is wrong.
Both errors of an equivalence question count: concluding equivalence and concluding its rival. The four statistics are independent; no correlation is
used. A positive correlation between them would lower the family error, and the bound of section 3.8
holds whatever the dependence.

RQ1 and RQ4 are read from percentile intervals of their bootstrap. RQ2 and RQ3 are read as in the
analysis after Amendment 8 (provenance.decide_margin_t): estimate +- t * s, s^2 the bootstrap variance
plus the variance of P placebo contrasts times (1 + 1/P), t with Satterthwaite's degrees of freedom,
and both calibrated by the placebo mean (section 3.8, 2026-12-06). Each contrast is its truth plus a bootstrap-sized error and a
papers error of the placebo spread; the placebos have the same spread and, for RQ3, the bias that
calibration removes; the margin's B has its own error. Standard errors are the discovery screen's
(matched-control bootstrap, PC5, random-split benefit), and multiples of them.

Version 2 (2026-12-05). Version 1 used a standard error of 0.01, at which no interval fits inside the
margin, so it counted only one of the two errors of RQ2 and RQ3 (outside review, 2026-12-04), and 2,000
bootstrap draws, whose percentile limits miss slightly more often than 10,000; its result is kept in
the output as `first_version`. Earlier runs of version 2 (2,000 draws; RQ2 on its upper margin and not
calibrated, before the sign convention was unified) are kept as `earlier_runs`.
Run from the repo root: uv run python paper/analysis/decision_rule_check.py
Writes paper/analysis/controls/decision_rule.json.
"""

import json
from pathlib import Path

import numpy as np
import provenance as pv

N, P, SEED = 50_000, 20, 20261205
DRAWS = 10_000  # bootstrap draws, as in the analysis (section 3.8)
DELTA = 0.05  # the margin's share of the benefit (section 3.8)
# RQ1 and RQ4 sit at zero, where their error rate does not depend on the standard error
SE_ZERO = 0.01
SCALES = (0.5, 1.0, 2.0, 4.0)  # multiples of the discovery screen's standard errors
LEVELS = {"family_level": pv.FAMILY_LEVEL, "95": 0.95}
HERE = Path("paper/analysis")
OUT = HERE / "controls/decision_rule.json"
KEYS = ("RQ1", "RQ2_equivalence", "RQ2_rival", "RQ3_equivalence", "RQ3_rival", "RQ4")
SETTING = "RQ2 and RQ3 at -delta*B, both calibrated"
OLD_SETTING = "RQ2 at +delta*B, not calibrated; RQ3 at -delta*B, calibrated"


def inputs() -> dict:
    """The discovery screen's standard errors and the margin's parts, from earlier pilot outputs."""
    pilot = json.loads((HERE / "pilot.json").read_text())
    mc = json.loads((HERE / "matched_control_F.json").read_text())
    pc5 = json.loads((HERE / "controls/PC5.json").read_text())
    pc8 = json.loads((HERE / "controls/PC8.json").read_text())
    questions = {}
    for name in ("RQ2", "RQ3"):
        f = pc5["per_case"][name]["F"]
        questions[name] = {
            "sign": -1, "se_boot": mc["se"][name], "spread": f["sd_over_replicates"],
            "bias": f["mean_difference"], "calibrate": True,
        }  # fmt: skip
    rs = pilot["random_split"]
    return {"b": rs["benefit"], "se_b": rs["se"], "delta": DELTA, "n_clusters": pc8["n_clusters"], "questions": questions}  # fmt: skip


def simulate(scale: float, inp: dict, rng) -> dict:
    """Error rates at both levels on the same simulated studies, by question and kind of error."""
    counts = {lv: dict.fromkeys(("family", *KEYS), 0) for lv in LEVELS}
    b_true, se_b = inp["b"], inp["se_b"] * scale
    for _ in range(N):
        wrong = dict.fromkeys(LEVELS, False)
        for name in ("RQ1", "RQ4"):
            boot = rng.normal(0.0, SE_ZERO) + SE_ZERO * rng.standard_normal(DRAWS)
            for lv, level in LEVELS.items():
                if pv.decide(boot, level) != "undecided":
                    counts[lv][name] += 1
                    wrong[lv] = True
        for name, q in inp["questions"].items():
            se, sd = q["se_boot"] * scale, q["spread"] * scale
            theta = q["sign"] * DELTA * b_true + q["bias"]
            est = theta + rng.normal(0.0, se) + rng.normal(0.0, sd)
            b_hat = b_true + rng.normal(0.0, se_b)
            theta_boot = est + se * rng.standard_normal(DRAWS)
            b_boot = b_hat + se_b * rng.standard_normal(DRAWS)
            placebo = q["bias"] + sd * rng.standard_normal(P)
            rival = "above" if q["sign"] > 0 else "below"
            for lv, level in LEVELS.items():
                d = pv.decide_margin_t(est, b_hat, theta_boot, b_boot, placebo, q["calibrate"], DELTA, inp["n_clusters"], level)  # fmt: skip
                if d in ("inside", rival):
                    kind = "equivalence" if d == "inside" else "rival"
                    counts[lv][f"{name}_{kind}"] += 1
                    wrong[lv] = True
        for lv in LEVELS:
            counts[lv]["family"] += wrong[lv]
    return {lv: {k: round(v / N, 4) for k, v in c.items()} for lv, c in counts.items()}


def t_quantiles(inp: dict) -> dict:
    """Quantile and degrees of freedom of the t interval of section 3.8 at the discovery screen's standard
    errors (without the margin's own error), for the precision of section 3.9."""
    out = {}
    for name, q in inp["questions"].items():
        se, sd, half = q["se_boot"], q["spread"], q["se_boot"] / np.sqrt(2)
        _, hi = pv.widened_t_interval(0.0, [-half, half], sd, P, inp["n_clusters"])
        v_boot, v_plac = se**2, sd**2 * (1 + 1 / P)
        df = (v_boot + v_plac) ** 2 / (v_plac**2 / (P - 1) + v_boot**2 / (inp["n_clusters"] - 1))  # fmt: skip
        out[name] = {"t": round(hi / np.sqrt(v_boot + v_plac), 4), "df": round(df, 1)}
    return out


def mc_se(rate: float) -> float:
    """Monte Carlo standard error of a simulated rate."""
    return round(float(np.sqrt(rate * (1 - rate) / N)), 5)


def main() -> None:
    old = json.loads(OUT.read_text()) if OUT.exists() else {}
    first = old.get("first_version", old if "version" not in old else None)
    earlier = old.get("earlier_runs", [])
    same = (old.get("n_studies"), old.get("draws"), old.get("setting", OLD_SETTING))
    if old.get("version") == 2 and same != (N, DRAWS, SETTING):
        keys = ("n_studies", "draws", "wrong_at_family_level", "wrong_at_95")
        family = {s: v["family_level"]["family"] for s, v in old["per_scale"].items()}
        extra = {"setting": same[2], "family_by_scale": family}
        earlier.append({k: old[k] for k in keys} | extra)
        for run in earlier:
            run.setdefault("setting", OLD_SETTING)
    inp = inputs()
    per_scale = {str(s): simulate(s, inp, np.random.default_rng([SEED, i])) for i, s in enumerate(SCALES)}  # fmt: skip
    out = {
        "version": 2, "setting": SETTING, "n_studies": N, "draws": DRAWS, "n_placebos": P, "correlation": 0.0, "inputs": inp,
        "t_quantile": t_quantiles(inp),
        "expected_independent": {lv: round(1 - level**4, 4) for lv, level in LEVELS.items()},
        "wrong_at_family_level": per_scale["1.0"]["family_level"]["family"],
        "wrong_at_95": per_scale["1.0"]["95"]["family"],
        "mc_se_at_family_level": mc_se(per_scale["1.0"]["family_level"]["family"]),
        "worst_at_family_level": max(v["family_level"]["family"] for v in per_scale.values()),
        "per_scale": per_scale, "first_version": first, "earlier_runs": earlier,
    }  # fmt: skip
    OUT.write_text(json.dumps(out, indent=1) + "\n")
    short = {k: v for k, v in out.items() if k not in ("inputs", "per_scale")}
    print(json.dumps(short))
    for s, v in per_scale.items():
        print(s, v["family_level"])


if __name__ == "__main__":
    main()
