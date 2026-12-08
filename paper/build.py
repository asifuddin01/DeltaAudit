"""Render paper/src/*.md to paper/*.md.

Numbers come from data files (<<path|format>>), citations from verified records ([@key; @key] or @key).
Fails on an unknown key or path, so nothing uncited or untraceable gets through. Standard library only.
Run: python3 paper/build.py
"""

import csv
import json
import math
import re
from collections import Counter
from pathlib import Path
from statistics import NormalDist

P = Path(__file__).parent
REFS = json.loads(
    re.sub("[¹²³]", "", (P / "literature/references.json").read_text())
)  # affiliation marks in one Crossref record
EV = {r["key"]: r for r in csv.DictReader(open(P / "literature/evidence_table.csv"))}
CHECK = {
    "n": 60,
    "errors": 1,
    "first_n": 45,
    "first_errors": 7,
}  # hand checks of rule-based exclusions, described in the text
FAMILY = {
    "mechpert2026": "Boubnovski Martell",
    "assaybench2026": "De Brouwer",
    "go2023": "The Gene Ontology Consortium",
}


def cdf(k: int, n: int, p: float) -> float:
    return sum(math.comb(n, i) * p**i * (1 - p) ** (n - i) for i in range(k + 1))


def exact_interval(k: int, n: int) -> tuple[float, float]:
    """Clopper-Pearson 95% interval by bisection."""

    def solve(f) -> float:  # f decreases in p
        lo, hi = 0.0, 1.0
        for _ in range(60):
            mid = (lo + hi) / 2
            lo, hi = (mid, hi) if f(mid) > 0 else (lo, mid)
        return lo

    return solve(lambda p: 0.025 - (1 - cdf(k - 1, n, p))) if k else 0.0, solve(
        lambda p: cdf(k, n, p) - 0.025
    )


def rate(p: float, n: int) -> str:
    """A rate of n replicates with its exact 95% interval."""
    lo, hi = exact_interval(round(p * n), n)
    return f"{p:.0%} ({lo:.0%} to {hi:.0%})"


def flow() -> dict:
    s = list(csv.DictReader(open(P / "literature/screening.csv")))
    log = list(csv.DictReader(open(P / "literature/search_log.csv")))
    gap = list(csv.DictReader(open(P / "literature/gap_hits.csv")))
    n = Counter(r["decision"] for r in s)
    why = Counter(r["reason"][:2] for r in s if r["decision"] == "include")
    ex = Counter(r["reason"][:2] for r in s if r["decision"] == "exclude")
    src = Counter(r["source"] for r in s)
    n_rule = sum(
        r["basis"] == "rule"
        and r["decision"] == "exclude"
        and r["reason"][:2] in ("X2", "X3", "X4", "X5", "X6")
        for r in s
    )
    lo, hi = exact_interval(CHECK["errors"], CHECK["n"])
    return {
        "check": {**CHECK, "lo": lo, "hi": hi, "max_missing": int(hi * n_rule)}, "ieee_hits": sum(int(r["hits"]) for r in log if r["source"].startswith("IEEE")),
        "screened": len(s), "included": n["include"], "excluded": n["exclude"], "background": n["background"],
        "i1": why["I1"], "i2": why["I2"], "i3": why["I3"], "t1": why["T1"], "by_reading": sum(r["basis"] == "read" for r in s),
        "x1": ex["X1"], "rule_excluded": n_rule,
        "database": src["database"], "snowball": src["snowball"], "targeted": src["targeted"],
        "n_db_searches": sum(r["source"] in ("EuropePMC", "arXiv", "OpenAlex") for r in log),
        "n_fulltext_searches": sum(r["source"] == "EuropePMC full text" for r in log),
        "n_citation_searches": sum(r["source"] == "OpenAlex citing works" for r in log),
        "n_ieee": sum(r["source"].startswith("IEEE") for r in log), "n_web": sum(r["source"].startswith("web search") for r in log),
        "n_gap_hits": len(gap), "n_gap_fulltext": sum(r["full_text_read"] == "yes" for r in gap),
        "hits": {r["query"]: r["hits"] for r in log if r["source"] == "EuropePMC full text"},
        "level": Counter(r["reading"] for r in EV.values()), "n_evidence": len(EV), "n_refs": len(REFS),
    }  # fmt: skip


def load(name: str) -> dict:
    return json.loads((P / name).read_text())


CTX = {
    "flow": flow(),
    "g": load("analysis/graph_premise.json"),
    "audit": load("literature/reporting_audit.json"),
    "dates": load("analysis/dates.json"),
    "go": load("analysis/go_archive.json"),
    "gol": load("analysis/go_layout.json"),
    "fit": load("analysis/feasibility.json"),
    "pilot": load("analysis/pilot.json"),
    "ext": load("analysis/pilot_extension.json"),
    "lev": load("analysis/levels.json"),
    "mc": load("analysis/matched_control.json"),
    "mcF": load("analysis/matched_control_F.json"),
    "cb": load("analysis/control_balance.json"),
    "pc": {
        n: load(f"analysis/controls/{f}.json")
        for n, f in (
            ("PC1", "PC1"),
            ("PC2", "PC2"),
            ("PC3", "PC3"),
            ("PC3_first", "PC3_first_run"),
            ("PC3_second", "PC3_second_run"),
            ("PC3_third", "PC3_third_run"),
            ("PC4", "PC4"),
            ("PC5", "PC5"),
            ("PC6", "PC6"),
            ("PC7", "PC7"),
            ("PC8", "PC8"),
        )
        if (P / f"analysis/controls/{f}.json").exists()
    },
    "e9": load("analysis/pc6_diagnostic.json"),
    "tim": load("analysis/timing.json"),
    "sp": load("analysis/sparse_check.json"),
    "gr": load("analysis/gene_rule.json"),
    "spx": load("analysis/strong_proxy.json"),
    "sc": load("analysis/scale_check.json"),
    "dry": load("analysis/gates/dry_run_discovery.json"),
    "ach": load("analysis/archive_check.json"),
    "rqb": load("analysis/rq2_archive_balance.json"),
}
CTX["tests"] = {"n": len(re.findall(r"^def test_", (P.parent / "tests/test_provenance.py").read_text(), re.M))}  # fmt: skip
CTX["tests_screens"] = {"n": len(re.findall(r"^def test_", (P.parent / "tests/test_screens.py").read_text(), re.M))}  # fmt: skip
CTX["tests_gates"] = {"n": sum(len(re.findall(r"^def test_", (P.parent / f"tests/test_{m}.py").read_text(), re.M)) for m in ("gates", "nadig", "archive", "screens"))}  # fmt: skip
# public dates (section 3.3, gate G2): the earlier of preprint and data release, and the GO releases around it
CTX["pub"] = {}
for _g, _s in CTX["dates"]["screens"].items():
    _rel = (_s.get("data_release") or {}).get("date")
    _pub = min(d for d in (_s["first_public"], _rel) if d)
    _near = sorted(_s.get("go_releases_near", {}).get("dates", []))
    _before = [r for r in _near if r < _pub]
    CTX["pub"][_g] = {"public": _pub, "data_release": _rel, "last": _before[-1] if _before else None,
                      "next": next((r for r in _near if r >= _pub), None), "earlier_by_data": bool(_rel and _rel < _s["first_public"])}  # fmt: skip
# the pre-screen releases follow the public dates (decision of 2026-12-07); go_archive.json dated them by the preprints
CTX["go"]["last_before_preprint"] = {
    k: dict(v) for k, v in CTX["go"]["last_before"].items()
}
_pinned = (P.parent / "data/checksums.sha256").read_text()
for _g in ("replogle", "nadig"):
    _rel = CTX["pub"][_g]["last"]
    CTX["go"]["last_before"][_g] = {"release": _rel}
    _f = f"data/raw/go_archive/goa_human_{_rel}/goa_human.gaf.gz"
    assert f"  {_f}\n" in _pinned, f"pre-screen release of {_g} not pinned"
# the hashed gate scripts (section 3.15): the list, its own hash, and whether every file still matches
_hl = (P / "analysis/gates/HASHES.sha256").read_text().split("\n")
_hl = [x.split("  ", 1) for x in _hl if x.strip()]
CTX["hashes"] = {"n": len(_hl), "sha": __import__("hashlib").sha256((P / "analysis/gates/HASHES.sha256").read_bytes()).hexdigest()[:12],
                 "stale": [f for h, f in _hl if __import__("hashlib").sha256((P.parent / f).read_bytes()).hexdigest() != h]}  # fmt: skip
# files changed after step 1 are deviations: each is logged in docs/DECISIONS.md and its new hash is in
# analysis/gates/DEVIATIONS.sha256 (section 3.14); any other change stops the build
_dv = P / "analysis/gates/DEVIATIONS.sha256"
_dv = (
    dict(reversed(x.split("  ", 1)) for x in _dv.read_text().splitlines() if x.strip())
    if _dv.exists()
    else {}
)
CTX["hashes"]["deviations"] = sorted(_dv)
CTX["hashes"]["stale"] = [f for f in CTX["hashes"]["stale"]
                          if _dv.get(f) != __import__("hashlib").sha256((P.parent / f).read_bytes()).hexdigest()]  # fmt: skip
# Amendment 10: the registered RQ2 test on the discovery graph
_g2 = CTX["dry"]["g10"]["RQ2"]
CTX["rq2_late_share"] = _g2["pairs_removed"] / CTX["ach"]["base_pairs"]
CTX["rq2_matched_gap"] = _g2["matched_removal_sensitivity"]["relative_gap"]
_rb = CTX["rqb"]
CTX["rq2_paper_placebo_share"] = _rb["one_placebo_pairs_removed"] / _rb["late_pairs"]
# G9: the strong rule of the authors' table (published wording minus strict form), and the z-test proxy
_gv = CTX["gr"]["strong_vs_gears_all"]
CTX["gr_extra"] = _gv["strong_any_row"]["kept"] - _gv["strict_measured"]["kept"]
_best = str(CTX["spx"]["best_threshold_strong_rule"])
CTX["spx65"] = CTX["spx"]["by_threshold"][_best]["strong_rule"]
CTX["spx65_differ"] = CTX["spx65"]["proxy_only"] + CTX["spx65"]["authors_only"]
# largest correlation of the screens' cluster effects at which the pooled detectable distance meets 0.15
_one = CTX["ext"]["planning"][0]["one_screen"]
CTX["ext"]["rho_limit"] = round(((0.15 / _one) ** 2 * 4 - 1) / 3, 2)
CTX["pilot"]["rq4_share_of_benefit"] = (
    CTX["pilot"]["rq4_detectable_benefit_difference_p10_p90"]
    / CTX["pilot"]["random_split"]["benefit"]
)
for _d in CTX["g"]["datasets"].values():
    _d["share_with_phenotype_term"] = (
        _d["evidence_graphs"]["phenotype_or_genetic_only"]["n_annotated"]
        / _d["n_targets"]
    )


def md(header: list[str], rows: list[list[str]]) -> str:
    lines = ["| " + " | ".join(header) + " |", "|" + "---|" * len(header)]
    return "\n".join(lines + ["| " + " | ".join(r) + " |" for r in rows])


def control_tables() -> dict[str, str]:
    """Markdown tables of the controls (analysis/controls/*.json)."""
    pc, level, out = CTX["pc"], CTX["pilot"]["random_split"]["benefit"], {}
    if "PC1" in pc:
        rows = []
        for m in sorted(pc["PC1"]["per_mixture"], key=float):
            c = pc["PC1"]["per_mixture"][m]
            d = c["decisions"]
            rows.append([m, f"{round(c['true_retained_share'], 2) + 0.0:.2f}", f"{c['true_contrast']:+.3f}", f"{c['ci_coverage']:.0%}",
                         f"{d['below']:.0%}", f"{d['undecided']:.0%}", f"{d['above']:.0%}", f"{c['mean_bootstrap_se']:.4f}", f"{c['sd_over_replicates']:.4f}"])  # fmt: skip
        out["pc1"] = md(["Cluster share of the covariance", "True retained share", "True contrast", "Interval contains the truth", "Decides below ½", "Undecided", "Decides above ½", "Mean bootstrap SE", "SD over replicates"], rows)  # fmt: skip
    if "PC2" in pc:
        rows = []
        for k in pc["PC2"]["per_cell"].values():
            n = pc["PC2"]["n_reps"]
            rows.append([f"{k['fraction']:.0%}", str(k["terms"]), f"{k['mean_difference']:+.4f}", f"{k['mean_difference'] / level:.1%}", rate(k["concludes_equivalent"], n), rate(k["difference_detected"], n)])  # fmt: skip
        out["pc2"] = md(["Genes planted", "Terms per planted gene", "Planted change in benefit", "as share of the benefit", "Equivalence concluded", "Difference detected"], rows)  # fmt: skip
    if "PC3" in pc:
        rows = []
        runs = (
            ("1", "PC3_first", "all terms"),
            ("2", "PC3_second", "all terms"),
            ("3", "PC3_third", "other terms"),
            ("4", "PC3", "matched removal"),
        )
        for run, key, control in runs:
            for name, c in pc[key]["per_case"].items():
                widened = (
                    f"{c['mean_widened_se']:.4f}" if "mean_widened_se" in c else "–"
                )
                plain = (
                    f"{c['difference_detected_without_the_widening']:.1%}"
                    if "mean_widened_se" in c
                    else f"{c['difference_detected']:.1%}"
                )
                n = pc[key]["n_reps"]
                detected = (
                    rate(c["difference_detected"], n) if "mean_widened_se" in c else "–"
                )
                rows.append([run, control, name, f"{round(c['mean_difference'], 4) + 0.0:+.4f}", f"{c['sd_over_replicates']:.4f}", f"{c['mean_bootstrap_se']:.4f}", widened, rate(c["concludes_equivalent"], n), detected, plain])  # fmt: skip
        out["pc3"] = md(["Run", "Control draws from", "Restriction imitated", "Mean difference", "SD over replicates", "Bootstrap SE", "Widened SE", "Equivalence concluded", "Difference detected (widened)", "Difference detected (bootstrap only)"], rows)  # fmt: skip
    if "PC5" in pc:
        rows = []
        for q, v in pc["PC5"]["per_case"].items():
            for k, label in (
                ("F", "matched removal"),
                ("I", "random removal of other terms"),
            ):
                c = v[k]
                n = pc["PC5"]["n_reps"]
                rows.append([q, label, f"{c['mean_difference']:+.4f} ({c['se_of_mean']:.4f})", f"{c['share_of_margin']:.1%}", f"{c['sd_over_replicates']:.4f}", f"{c['mean_bootstrap_se']:.4f}", f"{c['mean_widened_se']:.4f}", rate(c["concludes_equivalent"], n), rate(c["difference_detected"], n), f"{c['difference_detected_without_the_widening']:.1%}"])  # fmt: skip
        out["pc5"] = md(["Restriction imitated", "Control", "Mean contrast (SE)", "as share of the margin", "SD over replicates", "Bootstrap SE", "Widened SE", "Equivalence concluded", "Difference detected (widened)", "Difference detected (bootstrap only)"], rows)  # fmt: skip
    if "PC6" in pc:
        rows, margin, e9 = [], pc["PC6"]["margin"], CTX["e9"]["cells"]
        for key, k in pc["PC6"]["per_cell"].items():
            g = e9[key]
            n = pc["PC6"]["n_reps"]
            rows.append([f"{k['fraction']:.0%}", str(k["terms"]), f"{k['mean_difference']:+.4f}", f"{abs(k['mean_difference']) / margin:.0%}", rate(k["concludes_equivalent"], n), rate(k["difference_detected"], n), f"{g['share_of_genes']:.0%}", f"{g['share_running_out']:.0%}", f"{g['mean_share_of_own_terms_removed']:.0%}"])  # fmt: skip
        out["pc6"] = md(["Genes planted", "Terms per planted gene", "Contrast of the restriction and its control", "as share of the margin", "Equivalence concluded", "Difference detected", "Genes with a planted term, partners included", "of them, the control runs out of other terms", "Own terms the control removes"], rows)  # fmt: skip
    if "PC7" in pc:
        rows = []
        for q, v in pc["PC7"]["per_case"].items():
            for m, c in v["per_config"].items():
                n = pc["PC7"]["n_reps"]
                rows.append([q, f"{v['pairs']:,}", m, str(c["planted_genes"]), f"{c['planted_pairs']:,}", f"{c['mean_difference']:+.4f}", f"{c['share_of_margin']:.0%}", rate(c["concludes_equivalent"], n), rate(c["difference_detected"], n), f"{c['mean_widened_se']:.4f}"])  # fmt: skip
        out["pc7"] = md(["Restriction", "Pairs it removes", "Terms per planted gene", "Planted genes", "Planted pairs", "Contrast of the restriction and its control", "as share of the margin", "Equivalence concluded", "Difference detected", "Widened SE"], rows)  # fmt: skip
    if "PC8" in pc:
        rows = []
        for q, v in pc["PC8"]["per_case"].items():
            for c in v["per_config"].values():
                if "decision_t" not in c:  # still running
                    continue
                dt, (lo, hi) = c["decision_t"], c["inside_t_exact95"]
                rows.append([q, c["kind"], str(c["terms"]), str(c["n_reps"]), f"{c['mean_difference']:+.4f}", f"{c['share_of_margin']:.0%}", f"{dt['inside']:.0%} ({lo:.0%} to {hi:.0%})", f"{dt['undecided']:.0%}", f"{dt['above'] + dt['below']:.0%}", f"{c['decision_percentile']['inside']:.0%}", f"{c['equivalent_tost5_as_pc7']:.0%}", f"{c['mean_half_width_t']:.4f}", "yes" if c["meets_g8"] else "no"])  # fmt: skip
        out["pc8"] = md(["Restriction", "Planted terms", "Terms per planted gene", "Replicates", "Contrast of the restriction and its control", "as share of the margin", "Equivalence, decision rule (exact 95% interval)", "Undecided", "Beyond the margin", "Equivalence, PC7's interval at the decision level", "Equivalence, PC7's test at 5%", "Half-width of the interval", "Meets G8"], rows)  # fmt: skip
    rows = []
    for q, v in CTX["cb"]["cases"].items():
        for k, label in (
            ("restricted", "restricted graph"),
            ("I", "random removal of other terms (Amendment 3)"),
            ("F", "matched removal (Amendment 4)"),
            ("block_placebo", "block placebo (section 3.10)"),
        ):
            c = v[k]
            gap = "" if k == "restricted" else f"{c['neighbours_vs_restricted']:+.1%}"
            rows.append([q, label, f"{c['pairs_touched']:,.0f}", f"{c['joint_loss']:.0%}", f"{c['median_frequency']:.0f}", f"{c['mean_neighbours']:.0f}", gap, f"{c['mean_similarity_20']:.3f}", f"{c['overlap_20']:.0%}"])  # fmt: skip
    out["balance"] = md(["Restriction", "Graph", "Gene pairs sharing a removed term", "of them, lost together", "Median genes with a removed term", "Mean number of neighbours", "against the restricted graph", "Mean similarity to the 20 nearest", "20 nearest shared with the unrestricted graph"], rows)  # fmt: skip
    if "PC4" in pc:
        rows = []
        for f, c in pc["PC4"]["per_fraction"].items():
            rows.append([f"{float(f):.0%}", f"{c['random_benefit_change']:+.3f}", f"{c['cluster_disjoint_benefit_change']:+.3f}", f"{c['contrast_change']:+.3f}", f"{c['detected']:.0%}"])  # fmt: skip
        out["pc4"] = md(["Genes duplicated", "Change in random-fold benefit", "Change in cluster-disjoint benefit", "Change in the contrast", "Change detected"], rows)  # fmt: skip
    return out


def released() -> dict[str, float]:
    """Mean skill of the released predictors on all 1,070 discovery genes (DeltaAudit v1.1.0)."""
    rows = csv.DictReader(open(P.parent / "results/summary/model_table.csv"))
    out = {r["model"]: float(r["mean"]) for r in rows if (r["dataset"], r["metric"], r["fold"], r["analysis_set"]) == ("replogle_k562", "pspec_r", "pooled", "all")}  # fmt: skip
    graph = [out[m] for m in ("B3", "B2-GO", "M2")]
    return out | {"spread": max(graph) - min(graph)}


CTX["dr"] = load("analysis/controls/decision_rule.json")
CTX["rel"] = released()
# Four questions share a family-wise level of 5%: each decision is read from 98.75% intervals.
_z, _level = NormalDist().inv_cdf, 0.05 / 4
CTX["rule"] = {
    "level": 1 - _level,
    "per_question": _level,
    "limit": _level / 2,
    "z": _z(1 - _level / 2),
    "factor": (_z(1 - _level / 2) + _z(0.8)) / (_z(0.975) + _z(0.8)),
}
CTX["rule"] |= {
    # RQ1 to RQ3 one limit each, RQ4 two (section 3.8)
    "family_assigned": 5 * _level / 2,
    "g4_power": NormalDist().cdf(_z(0.975) + _z(0.8) - _z(1 - _level / 2)),
}
CTX["rule"] |= {
    "rq1_distance": CTX["rule"]["factor"]
    * CTX["pilot"]["rq1_detectable_distance_from_half"],
    "gate_distance": CTX["rule"]["factor"] * 0.15,
    "rho_limit": max(0.0, ((0.15 / CTX["rule"]["factor"] / _one) ** 2 * 4 - 1) / 3),
}


# Block placebos per contrast in the confirmatory analysis (section 3.8)
N_PLACEBOS = 20


def _blocks(q: str) -> dict:
    """Standard error of a matched contrast (section 3.9): cluster bootstrap, and with the spread between sets
    of papers (PC5) added as sigma^2 (1 + 1/P); power at zero difference with the t quantile of section 3.8,
    from analysis/decision_rule_check.py (pilot_amendment_8.md)."""
    margin, se = CTX["pilot"]["margins"]["5pct"], CTX["mcF"]["se"][q]
    f = CTX["pc"]["PC5"]["per_case"][q]["F"]
    sd = f["sd_over_replicates"]
    # criterion (a) of amendment 4, which decided calibration before 2026-12-06
    pc5_criterion = f["share_of_margin"] > 0.1
    total = math.hypot(se, sd * math.sqrt(1 + 1 / N_PLACEBOS))
    t = CTX["dr"]["t_quantile"][q]["t"]
    return {
        "bootstrap": se, "spread": sd, "total": total, "pc5_criterion": pc5_criterion, "margin_in_bootstrap": margin / se, "margin_in_totals": margin / total,
        "t": t, "df": CTX["dr"]["t_quantile"][q]["df"], "power": max(2 * NormalDist().cdf(margin / total - t) - 1, 0.0),
    }  # fmt: skip


CTX["blk"] = {q: _blocks(q) for q in ("RQ2", "RQ3")}
CTX["cb"]["touch_ratio"] = {
    q: v["I"]["pairs_touched"] / v["restricted"]["pairs_touched"]
    for q, v in CTX["cb"]["cases"].items()
}
CTX["cb"]["max_neighbour_gap"] = max(
    abs(v["F"]["neighbours_vs_restricted"]) for v in CTX["cb"]["cases"].values()
)
CTX["cb"]["max_neighbour_gap_random"] = max(
    abs(v["I"]["neighbours_vs_restricted"]) for v in CTX["cb"]["cases"].values()
)
CTX["table"] = control_tables()
if "PC1" in CTX["pc"]:
    _w = CTX["pc"]["PC1"]["per_mixture"].values()
    CTX["pc1_min_coverage"] = min(c["ci_coverage"] for c in _w)
    CTX["pc1_se_ratio"] = sum(
        c["mean_bootstrap_se"] / c["sd_over_replicates"] for c in _w
    ) / len(_w)


if "PC2" in CTX["pc"]:
    _b = CTX["pilot"]["random_split"]["benefit"]
    _cells = CTX["pc"]["PC2"]["per_cell"].values()
    CTX["pc2_smallest_share"] = min(c["mean_difference"] for c in _cells) / _b
    CTX["pc2_next_share"] = (
        min(c["mean_difference"] for c in _cells if c["difference_detected"] == 1.0)
        / _b
    )
if "PC3_first" in CTX["pc"]:
    _n = CTX["pc"]["PC3_first"]["n_reps"]
    _k = round(CTX["pc"]["PC3_first"]["per_case"]["RQ2"]["difference_detected"] * _n)
    CTX["pc3_first_k"], CTX["pc3_first_interval"] = _k, list(exact_interval(_k, _n))


_pc = CTX["pc"]
_runs23 = [c for k in ("PC3_second", "PC3_third") for c in _pc[k]["per_case"].values()]
CTX["pc3_max_rejection_23"] = max(c["difference_detected"] for c in _runs23)
CTX["pc3_max_plain_23"] = max(
    c["difference_detected_without_the_widening"] for c in _runs23
)
CTX["pc3_run4_widening"] = max(c["mean_widened_se"] / c["mean_bootstrap_se"] - 1 for c in _pc["PC3"]["per_case"].values())  # fmt: skip
_r3 = _pc["PC5"]["per_case"]["RQ3"]
CTX["pc5_bias_removed"] = 1 - _r3["F"]["share_of_margin"] / _r3["I"]["share_of_margin"]
_cells, _margin = _pc["PC6"]["per_cell"], _pc["PC6"]["margin"]
CTX["pc6_crit_margins"] = abs(_cells["0.4x10"]["mean_difference"]) / _margin
_one_term = [_cells[f"{f}x1"] for f in ("0.05", "0.2", "0.4")]
CTX["pc6_one_term_lo"] = min(abs(c["mean_difference"]) for c in _one_term) / _margin
CTX["pc6_one_term_hi"] = max(abs(c["mean_difference"]) for c in _one_term) / _margin
CTX["pc6_one_term_eq_lo"] = min(c["concludes_equivalent"] for c in _one_term)
CTX["pc6_one_term_eq_hi"] = max(c["concludes_equivalent"] for c in _one_term)
for _m in (1, 10):
    _sel = [v for v in CTX["e9"]["cells"].values() if v["terms"] == _m]
    for _k, _field in (("runout", "share_running_out"), ("removed", "mean_share_of_own_terms_removed")):  # fmt: skip
        CTX[f"e9_{_k}_{_m}_lo"] = min(v[_field] for v in _sel)
        CTX[f"e9_{_k}_{_m}_hi"] = max(v[_field] for v in _sel)
CTX["tim_four_2500"] = 4 * CTX["tim"]["per_size"]["2500"]["hours_per_screen"]
# three screens of 2,500 genes and one of 5,000 (outside review): E10 (dense) and the sparse code
_t, _sp = CTX["tim"]["per_size"], CTX["sp"]["per_size"]
CTX["tim_mix"] = 3 * _t["2500"]["hours_per_screen"] + _t["5000"]["hours_per_screen"]
for _key, _name in (("sp_mix", "sparse"), ("sp_mix_dense", "dense")):
    _h = f"hours_per_screen_{_name}"
    CTX[_key] = 3 * _sp["2500"][_h] + _sp["5000"][_h]
# Amendment 7: a test can fail at the real size if some configuration of PC7 rarely concludes equivalence
CTX["pc7"] = {
    q: {
        "can_fail": any(
            c["concludes_equivalent"] <= 0.1 for c in v["per_config"].values()
        ),
        "bound": max(c["share_of_margin"] for c in v["per_config"].values()),
        "eq_min": min(c["concludes_equivalent"] for c in v["per_config"].values()),
    }
    for q, v in _pc["PC7"]["per_case"].items()
}
# RQ1: the true retained share that the rival needs, at the discovery screen's precision (section 3.7)
_d = CTX["pilot"]["rq1_detectable_distance_from_half"]
CTX["rq1_rival_needs"] = 0.5 + _d / (_z(0.975) + _z(0.8)) * (CTX["rule"]["z"] + _z(0.8))
# inputs of the knowledge side with their SHA-256 (section 3.3)
_SHA = dict(reversed(line.split()) for line in (P.parent / "data/checksums.sha256").read_text().splitlines() if line.strip())  # fmt: skip
_GO = "data/raw/go_archive/goa_human_{}/goa_human.gaf.gz"
_OBO = "data/raw/go_archive/go_basic_obo_{}/go-basic.obo"
_INPUTS = [
    ("The graph of RQ1, RQ3 and RQ4, the benefit *B* of the margin, the clusters, the null's quintiles, the annotation counts of RQ4 and the second dating of RQ2", "registered (" + CTX["g"]["go_release"] + ")", "data/raw/go/go_human_gaf_2026-08-05/HUMAN-uniprot.gaf.gz"),
    ("Base graph of the registered RQ2 test (last old layout)", CTX["go"]["layout"]["last_old"], _GO.format(CTX["go"]["layout"]["last_old"])),
    ("Early pairs, Replogle screens (RPE1, genome-wide K562)", CTX["go"]["last_before"]["replogle"]["release"], _GO.format(CTX["go"]["last_before"]["replogle"]["release"])),
    ("Early pairs, Nadig screens (HepG2, Jurkat)", CTX["go"]["last_before"]["nadig"]["release"], _GO.format(CTX["go"]["last_before"]["nadig"]["release"])),
    ("Term identifiers across releases", ", ".join(sorted({CTX["go"]["last_before"]["replogle"]["release"], CTX["go"]["last_before"]["nadig"]["release"], CTX["go"]["layout"]["last_old"]})), "go-basic.obo of the same three releases"),
]  # fmt: skip
_rows = []
for what, release, path in _INPUTS:
    if path.startswith("data/"):
        _rows.append([what, release, f"`{path}`", f"`{_SHA[path][:16]}…`"])
    else:
        dates = release.split(", ")
        shas = ", ".join(f"`{_SHA[_OBO.format(d)][:12]}…`" for d in dates)
        _rows.append([what, release, path, shas])
CTX["table"]["inputs"] = md(["Quantity", "GO release", "File", "SHA-256"], _rows)
# decision rule, version 2: per-question error at the discovery screen's standard errors
_fl = CTX["dr"]["per_scale"]["1.0"]["family_level"]
_per_q = [_fl["RQ1"], _fl["RQ4"]] + [_fl[f"{q}_equivalence"] + _fl[f"{q}_rival"] for q in ("RQ2", "RQ3")]  # fmt: skip
CTX["dr_question_min"], CTX["dr_question_max"] = min(_per_q), max(_per_q)
_er = CTX["dr"]["earlier_runs"][0]
CTX["dr_earlier_mc_se"] = math.sqrt(_er["wrong_at_family_level"] * (1 - _er["wrong_at_family_level"]) / _er["n_studies"])  # fmt: skip
# Amendment 8: G8 rewritten; a question stays if planting moves its contrast beyond the margin and the
# decision rule then concludes equivalence in at most 10% of 100 replicates (PC8)
CTX["pc8"] = {
    q: {
        "meets": v["meets_g8"],
        "bound": v["bound_share_of_margin"],
        "bound_new": max(c["share_of_margin"] for c in v["per_config"].values() if c["kind"] == "new"),
        "bound_copied": max(c["share_of_margin"] for c in v["per_config"].values() if c["kind"] == "copied"),
        "n_beyond": sum(c["beyond_margin"] for c in v["per_config"].values()),
        "eq_t_min": min(c["decision_t"]["inside"] for c in v["per_config"].values()),
        "eq_t_max": max(c["decision_t"]["inside"] for c in v["per_config"].values()),
        "eq_pct_min": min(c["decision_percentile"]["inside"] for c in v["per_config"].values()),
        "eq_tost_min": min(c["equivalent_tost5_as_pc7"] for c in v["per_config"].values()),
        "new_eq_t": [f(c["decision_t"]["inside"] for c in v["per_config"].values() if c["kind"] == "new") for f in (min, max)],
        "new_eq_tost": [f(c["equivalent_tost5_as_pc7"] for c in v["per_config"].values() if c["kind"] == "new") for f in (min, max)],
        "configs": {
            k.replace(":", "_"): c | {
                "first_share": abs(sum(r[0] for r in c["rows"][: _pc["PC8"]["n_first"]]) / _pc["PC8"]["n_first"]) / _pc["PC8"]["margin"],
                "mc_lo": (abs(c["mean_difference"]) - 1.96 * c["sd_over_replicates"] / math.sqrt(c["n_reps"])) / _pc["PC8"]["margin"],
                "mc_hi": (abs(c["mean_difference"]) + 1.96 * c["sd_over_replicates"] / math.sqrt(c["n_reps"])) / _pc["PC8"]["margin"],
            }
            for k, c in v["per_config"].items()
        },
        "copied_genes": {str(m): min(CTX["pilot"]["n_genes"], round(v["pairs"] / m)) for m in (3, 10)},
    }
    for q, v in _pc.get("PC8", {}).get("per_case", {}).items()
    if "meets_g8" in v
}  # fmt: skip


def check_claims() -> None:
    """Sentences of sections 3.8 to 3.10, 3.15 and 3.17 that a changed result would make false."""
    pc, margin = CTX["pc"], CTX["pilot"]["margins"]["5pct"]
    assert CTX["pc1_min_coverage"] >= 0.9, "PC1 coverage"
    for c in pc["PC1"]["per_mixture"].values():
        wrong = "below" if c["true_retained_share"] > 0.5 else "above"
        assert c["decisions"][wrong] == 0, f"PC1 wrong decision {c}"
    cell = pc["PC2"]["per_cell"]["0.4x10"]
    assert cell["difference_detected"] == 1.0 and cell["concludes_equivalent"] == 0.0, "PC2"  # fmt: skip
    runs = [pc[k]["per_case"] for k in ("PC3_first", "PC3_second", "PC3_third", "PC3")]
    first, second, third, _ = runs
    assert first["RQ2"]["difference_detected"] > 0.1 >= first["RQ3"]["difference_detected"], "PC3 first run"  # fmt: skip
    assert all(c["concludes_equivalent"] == 1.0 for run in runs for c in run.values()), "PC3 equivalence"  # fmt: skip
    assert all(c["difference_detected"] <= 0.1 for run in runs[1:] for c in run.values()), "PC3 runs 2 to 4"  # fmt: skip
    assert all(c["difference_detected_without_the_widening"] > c["difference_detected"] for run in (second, third) for c in run.values()), "PC3 widening"  # fmt: skip
    assert CTX["pc3_run4_widening"] < 0.05, "PC3 fourth run: the widening of amendment 2 hardly matters"  # fmt: skip
    assert pc["PC4"]["per_fraction"]["0.3"]["detected"] == 1.0, "PC4"
    (i2, f2), (i3, f3) = ((v["I"], v["F"]) for v in (pc["PC5"]["per_case"][q] for q in ("RQ2", "RQ3")))  # fmt: skip
    assert f2["share_of_margin"] <= 0.1 and f2["concludes_equivalent"] >= 0.9 and f2["difference_detected"] <= 0.1, "PC5 RQ2 met"  # fmt: skip
    assert abs(f2["mean_difference"]) < 2 * f2["se_of_mean"] and i2["mean_difference"] < 0, "PC5 RQ2 direction"  # fmt: skip
    assert f3["share_of_margin"] > 0.1 and f3["difference_detected"] > 0.1 and f3["concludes_equivalent"] >= 0.9, "PC5 RQ3: (a) and (c) not met, (b) met"  # fmt: skip
    assert i3["share_of_margin"] > f3["share_of_margin"] and min(i3["mean_difference"], f3["mean_difference"]) > 0, "PC5 RQ3 direction"  # fmt: skip
    assert CTX["blk"]["RQ3"]["pc5_criterion"] and not CTX["blk"]["RQ2"]["pc5_criterion"], "calibration"  # fmt: skip
    assert all(v["F"]["difference_detected_without_the_widening"] > v["F"]["difference_detected"] for v in pc["PC5"]["per_case"].values()), "PC5 widening"  # fmt: skip
    cells, crit = pc["PC6"]["per_cell"], pc["PC6"]["per_cell"]["0.4x10"]
    assert crit["concludes_equivalent"] == 0.0 and crit["difference_detected"] < 1.0, "PC6 criterion"  # fmt: skip
    assert all(c["concludes_equivalent"] == 0.0 for c in cells.values() if abs(c["mean_difference"]) >= margin), "PC6: no equivalence at the margin or beyond"  # fmt: skip
    assert all(crit["mean_widened_se"] > cells[f"{f}x3"]["mean_widened_se"] for f in ("0.05", "0.2", "0.4")), "PC6 standard error"  # fmt: skip
    assert pc["PC6"]["calibrated_by"] == 0.0 and all(abs(c["mean_difference"]) < margin for c in _one_term), "PC6 one-term cells"  # fmt: skip
    real = [
        CTX["e9"]["real"][q]["mean_share_of_own_terms_removed"] for q in ("RQ2", "RQ3")
    ]
    assert CTX["e9_removed_1_lo"] <= min(real) and max(real) <= CTX["e9_removed_1_hi"], "E9: the real restrictions resemble the one-term cells"  # fmt: skip
    assert CTX["rel"]["spread"] > margin, "margin against the spread of methods"
    dr, expected = CTX["dr"], CTX["dr"]["expected_independent"]["family_level"]
    assert dr["version"] == 2 and dr["first_version"]["wrong_at_family_level"] < expected, "decision rule: version 1 undercounted"  # fmt: skip
    assert abs(dr["wrong_at_family_level"] - expected) <= 3 * dr["mc_se_at_family_level"], "decision rule: as expected"  # fmt: skip
    assert expected <= 0.05 < dr["wrong_at_95"], "decision rule: bound"
    gap = dr["earlier_runs"][0]["wrong_at_family_level"] - dr["wrong_at_family_level"]
    assert 0 < gap <= 2 * math.hypot(CTX["dr_earlier_mc_se"], dr["mc_se_at_family_level"]), "decision rule: 2,000 draws"  # fmt: skip
    assert dr["per_scale"]["4.0"]["family_level"]["family"] < min(v["family_level"]["family"] for k, v in dr["per_scale"].items() if k != "4.0"), "decision rule: large SE"  # fmt: skip
    tim = CTX["tim"]["per_size"]
    assert CTX["sp_mix"] <= 24 < CTX["tim_mix"], "compute budget: sparse fits, E10 dense did not"  # fmt: skip
    sp = CTX["sp"]
    assert not CTX["hashes"]["stale"], f"gate scripts changed after hashing: {CTX['hashes']['stale']}"  # fmt: skip
    gates_src = (P / "analysis/gates.py").read_text()
    for _g, _r in (("replogle", "2021-12-15"), ("nadig", "2024-04-24")):
        assert CTX["pub"][_g]["last"] == _r == CTX["go"]["last_before"][_g]["release"], f"pre-screen release of {_g}"  # fmt: skip
        assert f"goa_human_{_r}/goa_human.gaf.gz" in gates_src, f"gates.py reads the pre-screen release of {_g}"  # fmt: skip
    g10 = CTX["dry"]["g10"]
    assert g10["RQ2"]["within"] and not g10["RQ2"]["matched_removal_sensitivity"]["within"] and g10["RQ3"]["within"], "Amendment 10 balance"  # fmt: skip
    assert g10["RQ2"]["pairs_removed"] == CTX["ach"]["per_release"]["goa_human_2021-12-15"]["late_pairs"] == CTX["rqb"]["late_pairs"], "one restriction"  # fmt: skip
    sc, pil = CTX["sc"], CTX["pilot"]
    assert sc["log"]["benefit"] == pil["random_split"]["benefit"] and all(sc["log"]["se"][q] == pil["se"][q] for q in ("RQ1", "RQ3")), "scale check reproduces the pilot"  # fmt: skip
    assert sc["log"]["se"]["RQ2_second_dating"] == pil["se"]["RQ2"], "scale check reproduces the pilot"  # fmt: skip
    assert sc["holds"]["benefit_interval_excludes_zero"] and all(sc["holds"]["rq2_rq3_precision_within_ratio"].values()), "design holds on the z scale"  # fmt: skip
    assert max(abs(v - 1) for v in sc["z_over_log_se_over_margin"].values()) <= 0.07, "within 7%"  # fmt: skip
    gv = CTX["gr"]["strong_vs_gears_all"]["strict_measured"]
    assert gv["kept"] == gv["both"] == CTX["gr"]["gears_all_conditions"] and gv["jaccard"] == 1.0, "G9 rule exact"  # fmt: skip
    assert CTX["gr"]["strict_measured_rows_per_gene_max"] == 1, "one strong row per gene"  # fmt: skip
    proxy = int(re.search(r"^PROXY_DEG = (\d+)", (P / "analysis/screens.py").read_text(), re.M).group(1))  # fmt: skip
    assert proxy == CTX["spx"]["best_threshold_strong_rule"], "screens.PROXY_DEG is the calibrated threshold"  # fmt: skip
    assert max(sp["discovery"][f]["max_abs_prediction_difference"] for f in ("random", "cluster")) < 1e-12, "sparse = dense"  # fmt: skip
    assert sp["per_size"]["5000"]["hours_per_screen_sparse"] < sp["per_size"]["5000"]["hours_per_screen_dense"] < tim["5000"]["hours_per_screen"], "timing"  # fmt: skip
    p7, c3 = CTX["pc7"], pc["PC7"]["per_case"]["RQ3"]["per_config"]["3"]
    assert not p7["RQ2"]["can_fail"] and not p7["RQ3"]["can_fail"], "PC7: neither test can fail"  # fmt: skip
    assert p7["RQ2"]["eq_min"] == 1.0, "PC7 RQ2: equivalence in every replicate"
    assert c3["share_of_margin"] == p7["RQ3"]["bound"] and c3["concludes_equivalent"] == p7["RQ3"]["eq_min"] > 0.1, "PC7 RQ3"  # fmt: skip
    # PC8 (Amendment 8): new terms repeat PC7; RQ3 meets G8 narrowly through copied terms; RQ2 does not
    p8, n_first = pc["PC8"], pc["PC8"]["n_first"]
    for q in ("RQ2", "RQ3"):
        for m, c7 in pc["PC7"]["per_case"][q]["per_config"].items():
            c8 = p8["per_case"][q]["per_config"][f"new:{m}"]
            first = sum(r[0] for r in c8["rows"][:n_first]) / n_first
            assert abs(first - c7["mean_difference"]) < 1e-4, f"PC8 repeats PC7 {q} {m}"
            assert c8["equivalent_tost5_as_pc7"] == c7["concludes_equivalent"], f"PC8 repeats PC7's scoring ({q}, {m})"  # fmt: skip
    r2, r3 = CTX["pc8"]["RQ2"], CTX["pc8"]["RQ3"]
    assert not r2["meets"] and r2["n_beyond"] == 0 and r2["bound"] == r2["bound_copied"] > r2["bound_new"], "PC8 RQ2"  # fmt: skip
    cc3, cc10 = r3["configs"]["copied_3"], r3["configs"]["copied_10"]
    assert r3["meets"] and [k for k, c in r3["configs"].items() if c["meets_g8"]] == ["copied_3"], "PC8 RQ3: one configuration meets G8"  # fmt: skip
    assert min(cc3["first_share"], cc3["share_of_margin"]) > 1 and cc3["decision_t"]["inside"] == 0 == cc3["decision_t"]["below"], "PC8 RQ3: beyond, never equivalent, undecided"  # fmt: skip
    assert cc3["share_of_margin"] == max(c["share_of_margin"] for c in r3["configs"].values()), "PC8 RQ3: strongest planting"  # fmt: skip
    assert cc3["mc_lo"] < 1 < cc3["mc_hi"] and r3["bound"] == cc3["share_of_margin"], "PC8 RQ3: narrowly"  # fmt: skip
    assert r3["bound_new"] < 1 and cc10["share_of_margin"] < cc3["share_of_margin"], "PC8 RQ3: the other plantings stay inside"  # fmt: skip
    assert r3["new_eq_t"][0] <= 0.1 < r3["new_eq_tost"][0] and r3["new_eq_t"][1] < r3["new_eq_tost"][1], "PC8 RQ3: PC7's rule at the decision level"  # fmt: skip
    assert r3["copied_genes"]["10"] < r3["copied_genes"]["3"], "PC8 RQ3: fewer genes with ten copied terms"  # fmt: skip


# Stage 4: step 2 of the registration (the addendum), rendered only once its source exists
S4_SCREENS = ("rpe1", "k562_gw", "hepg2", "jurkat")
S4_NAME = {
    "rpe1": "RPE1",
    "k562_gw": "K562, genome-wide",
    "hepg2": "HepG2",
    "jurkat": "Jurkat",
}


def _log_times(path: Path) -> tuple[str, str, bool]:
    lines = path.read_text().splitlines()
    start = lines[0].split(" | ")[1]
    end = [x for x in lines if x.startswith("# exit")][-1].split(" | ")[1]
    return start, end, lines[-1].startswith("# exit 0")


def _sha(path: Path) -> str:
    import hashlib

    return hashlib.sha256(path.read_bytes()).hexdigest()


def stage4() -> dict:
    g = P / "analysis/gates"
    lj = lambda n: json.loads((g / f"{n}.json").read_text())  # noqa: E731
    s4: dict = {s: {"name": S4_NAME[s]} for s in S4_SCREENS}
    for s in S4_SCREENS:
        s4[s] |= {
            "g9": lj(f"G9_{s}"),
            "g2": lj(f"G2_{s}"),
            "g10": lj(f"G10_{s}")["per_restriction"],
            "r0": lj(f"r0_{s}"),
        }
        assert (
            _sha(g / f"G9_{s}.tsv") == s4[s]["g9"]["list_sha256"]
        ), f"gene list of {s} changed"
    for s in ("hepg2", "jurkat"):
        s4[s]["facts"] = lj(f"nadig_{s}_facts")
    s4 |= {"g3": lj("G3"), "g4": lj("G4"), "g7": lj("G7")}
    logs = sorted(
        x for x in (g / "logs").glob("[0-9][0-9]_*.log") if x.name != "00_runner.log"
    )
    times = [_log_times(x) for x in logs]
    assert all(ok for *_, ok in times), "a gate step did not finish"
    s4["run"] = {"start": times[0][0][:16], "end": max(x[1] for x in times)[:16], "steps": len(logs),
                 "hashes_ok": (g / "logs/00_hashes.log").read_text().count(": OK"),
                 "verify": [x for x in (g / "logs/01_verify.log").read_text().splitlines() if x.startswith("verify ok")][0]}  # fmt: skip
    rq2 = [
        s
        for s in S4_SCREENS
        if s4[s]["g2"]["coverage_passes"] and s4[s]["g10"]["RQ2"]["within"]
    ]
    # G3 was run twice (deviation 1): the rerun must reproduce every line the stopped run wrote
    first = [
        x
        for x in (g / "logs/40_G3.run1-crashed.txt").read_text().splitlines()
        if x.startswith(("placebo", "PC8"))
    ]
    again = [
        x
        for x in (g / "logs/40_G3.log").read_text().splitlines()
        if x.startswith(("placebo", "PC8"))
    ]
    assert (
        again[: len(first)] == first
    ), "the G3 rerun does not reproduce the stopped run"
    s4["rerun_lines"] = len(first)
    pooled = s4["g3"]["RQ3"].get("pc8_pooled", {})
    if pooled:
        best = max(pooled, key=lambda c: abs(pooled[c]["mean_planted"]))
        s4["rq3_pc8"] = {"config": best, "share": abs(pooled[best]["mean_planted"]) / s4["g3"]["margin"],
                         "inside": pooled[best]["inside_share"]}  # fmt: skip
    fam = {"RQ1": s4["g4"]["passes"], "RQ2": s4["g3"]["RQ2"]["in_family"] and bool(rq2), "RQ3": s4["g3"]["RQ3"]["in_family"], "RQ4": True}  # fmt: skip
    s4 |= {"rq2_screens": rq2, "family": fam, "in_family": ", ".join(q for q in fam if fam[q]),
           "out_of_family": ", ".join(q for q in fam if not fam[q]) or "none"}  # fmt: skip
    s4["smoke"] = json.loads((P / "analysis/results/smoke.json").read_text())
    s4["syn"] = json.loads((P / "analysis/results/synthetic_runs.json").read_text())
    assert s4["syn"]["identical"], "the synthetic runs differ"
    h2 = [
        x.split(maxsplit=1)
        for x in (g / "HASHES_step2.sha256").read_text().splitlines()
    ]
    stale = [f for d, f in h2 if _sha(P.parent / f) != d]
    assert not stale, f"files changed after the step-2 hash list: {stale}"
    conf = dict((f, d) for d, f in h2)["paper/analysis/confirmatory.py"]
    assert (
        conf == s4["syn"]["script_sha256"]
    ), "the synthetic runs used another version of confirmatory.py"
    s4["step2"] = {
        "n": len(h2),
        "sha": _sha(g / "HASHES_step2.sha256")[:12],
        "confirmatory": conf[:12],
    }
    inputs = [
        x.split(maxsplit=1)
        for x in (g / "INPUTS_step2.sha256").read_text().splitlines()
    ]
    pinned = dict((f, d) for d, f in (x.split(maxsplit=1) for x in (P.parent / "data/checksums.sha256").read_text().splitlines() if x.strip()))  # fmt: skip
    assert all(
        pinned[f] == d for d, f in inputs if f in pinned
    ), "an input differs from its pinned checksum"
    s4["n_inputs"], s4["n_inputs_pinned"] = len(inputs), sum(
        f in pinned for _, f in inputs
    )
    # tables
    f3 = lambda x: f"{x:.3f}"  # noqa: E731
    s4["t_lists"] = md(["Screen", "Rows of the table", "Strong", "Genes (30 cells or more)", "Scored", "Median cells", "SHA-256 of the list"],
                       [[s4[s]["name"], f"{s4[s]['g9']['rows']:,}", f"{s4[s]['g9']['strong_rows']:,}", f"{s4[s]['g9']['genes']:,}",
                         f"{s4[s]['g9']['scored']:,}", f"{s4[s]['g9']['median_cells']:.0f}", f"`{s4[s]['g9']['list_sha256'][:16]}…`"] for s in S4_SCREENS])  # fmt: skip
    s4["t_g2g10"] = md(["Screen", "Pre-screen release", "Coverage (G2)", "RQ2 pairs removed", "RQ2 amount gap", "RQ2 neighbour gap", "RQ3 pairs removed", "RQ3 neighbour gap"],
                       [[s4[s]["name"], s4[s]["g2"]["dates"]["last_release_before"], f"{s4[s]['g2']['coverage']:.1%}",
                         f"{s4[s]['g10']['RQ2']['pairs_removed']:,}", f"{s4[s]['g10']['RQ2']['amount']['relative_gap']:.1%}",
                         f"{s4[s]['g10']['RQ2']['neighbours']['relative_gap']:.1%}", f"{s4[s]['g10']['RQ3']['pairs_removed']:,}",
                         f"{s4[s]['g10']['RQ3']['relative_gap']:.1%}"] for s in S4_SCREENS])  # fmt: skip
    s4["t_g4"] = md(["Screen", "Genes", "Scored", "Measured genes dropped (not finite)", "SE of θ₁", "r₀"],
                    [[s4[s]["name"], f"{s4['g4']['per_screen'][s]['genes']:,}", f"{s4['g4']['per_screen'][s]['scored']:,}",
                      str(s4["g4"]["per_screen"][s]["measured_genes_dropped"]), f"{s4['g4']['per_screen'][s]['se']:.4f}",
                      f"{s4[s]['r0']['r0']:.2f} (SD {s4[s]['r0']['sd']:.2f})"] for s in S4_SCREENS])  # fmt: skip
    s4["t_g7"] = md(["Screen", "Median cells", "Reliability from the pseudobulk (quartiles)", "Split-half, Spearman–Brown (quartiles)"],
                    [[s4[s]["name"], f"{s4['g7'][s]['median_cells']:.0f}", ", ".join(f3(q) for q in s4["g7"][s]["reliability_from_pseudobulk"]),
                      ", ".join(f3(q) for q in s4["g7"][s].get("split_half", [])) or "no single cells here"] for s in S4_SCREENS])  # fmt: skip
    s4["t_smoke"] = md(["Screen", "Genes", "Measured genes", "Projected hours, 20 placebos", "50 placebos"],
                       [[s4[s]["name"], f"{s4['smoke'][s]['genes']:,}", f"{s4['smoke'][s]['measured']:,}",
                         f"{s4['smoke'][s]['projected_hours']['20']:.1f}", f"{s4['smoke'][s]['projected_hours']['50']:.1f}"] for s in S4_SCREENS])  # fmt: skip
    s4["t_inputs"] = md(
        ["File", "SHA-256"], [[f"`{f}`", f"`{d[:16]}…`"] for d, f in inputs]
    )
    pc = {}
    for q in ("RQ2", "RQ3"):
        r = s4["g3"][q]
        rows = []
        for size, v in sorted(r["pc8"].items(), key=lambda kv: int(kv[0])):
            best = max(v["per_config"].items(), key=lambda kv: kv[1]["share_of_margin"])
            rows.append([q, f"{int(size):,}", ", ".join(S4_NAME[s] for s in S4_SCREENS if str(r["sizes"][s]) == str(size)) or "(between)",
                         f"{best[0]}", f"{best[1]['share_of_margin']:.0%}", f"{best[1]['inside_share']:.0%} of {best[1]['reps']}"])  # fmt: skip
        pc[q] = rows
    s4["t_pc8"] = md(["Question", "Pairs removed (discovery scale)", "Size of", "Planting with the largest effect", "Its mean effect, share of the margin", "Called equivalent"],
                     pc["RQ2"] + pc["RQ3"])  # fmt: skip
    return s4


if (P / "src/04_addendum.md").exists():
    CTX["s4"] = stage4()


check_claims()


def number(m: re.Match) -> str:
    path, _, spec = m.group(1).partition("|")
    v = CTX
    for part in path.split("."):
        part = part.replace("~", ".")
        v = v[int(part)] if isinstance(v, list) else v[part]
    return format(v, spec) if spec else str(v)


def family(key: str) -> str:
    r = REFS[key]
    fams = r.get("families") or [a.split()[-1] for a in r["authors"]]
    first = FAMILY.get(key, fams[0])
    if key in FAMILY and key == "go2023":
        return first
    return (
        first
        if len(fams) == 1
        else f"{first} and {fams[1]}" if len(fams) == 2 else f"{first} et al."
    )


def _label(key: str) -> tuple[str, str]:
    return family(key), REFS[key]["year"]


SUFFIX: dict[str, str] = {}
for _lab in {_label(k) for k in REFS}:
    same = sorted(k for k in REFS if _label(k) == _lab)
    if len(same) > 1:
        SUFFIX |= {k: chr(97 + i) for i, k in enumerate(same)}


def year(key: str) -> str:
    return REFS[key]["year"] + SUFFIX.get(key, "")


def level(key: str) -> str:
    return EV[key]["reading"] if key in EV else "R"


def preprint(r: dict) -> bool:
    return r["id"].startswith("arXiv") or r.get("type") == "posted-content"


def entry(key: str) -> str:
    r = REFS[key]
    au = r["authors"]
    names = ", ".join(au[:6]) + (" et al." if len(au) > 6 else "")
    link = (
        f"https://arxiv.org/abs/{r['id'][6:]}"
        if r["id"].startswith("arXiv")
        else f"https://doi.org/{r['id']}"
    )
    vol = f" {r['volume']}" if r.get("volume") else ""
    pages = f", {r['pages']}" if r.get("pages") else ""
    tag = " Preprint." if preprint(r) else ""
    return f"- {names} ({year(key)}). {r['title'].rstrip('.')}. *{r['venue']}*{vol}{pages}.{tag} <{link}> [{level(key)}]"


def render(src: Path) -> str:
    t = re.sub(r"<<([^>]+)>>", number, src.read_text())
    used: dict[str, None] = {}

    def group(m: re.Match) -> str:
        out = []
        for k in re.findall(r"@([a-z0-9_]+)", m.group(1)):
            used.setdefault(k)
            out.append(f"{family(k)}, {year(k)} [{level(k)}]")
        return "(" + "; ".join(out) + ")"

    def narrative(m: re.Match) -> str:
        k = m.group(1)
        used.setdefault(k)
        return f"{family(k)} ({year(k)}) [{level(k)}]"

    t = re.sub(r"\[(@[^\]]+)\]", group, t)
    t = re.sub(r"(?<![\w@/.])@([a-z][a-z0-9_]+)", narrative, t)
    refs = "\n".join(sorted((entry(k) for k in used), key=lambda e: e.lower()))
    if not used:
        return f"<!-- Generated by paper/build.py from paper/src/{src.name}. Edit the source, not this file. -->\n\n{t.rstrip()}\n"
    note = ("Every entry was resolved against Crossref or arXiv (`literature/references.json`). Reading level: F full text, "
            "P full text obtained and relevant parts read, A abstract only, R record verified, cited for existence or definition only.")  # fmt: skip
    return f"<!-- Generated by paper/build.py from paper/src/{src.name}. Edit the source, not this file. -->\n\n{t.rstrip()}\n\n## References\n\n{note}\n\n{refs}\n"


def main() -> None:
    for src in sorted((P / "src").glob("*.md")):
        (P / src.name).write_text(render(src))
        print("wrote", src.name)


if __name__ == "__main__":
    main()
