"""Render paper/src/*.md to paper/*.md.

Numbers come from data files (<<path|format>>), citations from verified records ([@key; @key] or @key).
Fails on an unknown key or path, so nothing uncited or untraceable gets through. Standard library only.
Run: python3 paper/build.py
"""

import csv
import json
import math
import re
import shutil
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


# Stage 5: the manuscript, rendered only once its source exists. It reads the outcome files: the primary
# run (checked against the hash that its log printed), the eleven secondary items and the post-hoc check.
RES = P / "analysis/results"
SECONDARY_ITEMS = ("from_primary", "corum", "rq3_controls", "rq2_versions", "cluster_disjoint", "thinning",
                   "settings", "metrics", "predictors", "pc8_screens", "rq5")  # fmt: skip
SETTINGS = ("k=5", "k=10", "k=50", "tau=0", "tau=0.05", "tau=0.2", "propagated")


def _npy(path: Path, key: str) -> list[float]:
    """A one-dimensional float64 array of an .npz file, read with the standard library."""
    import sys
    import zipfile
    from array import array

    with zipfile.ZipFile(path) as z:
        raw = z.read(f"{key}.npy")
    assert raw[:6] == b"\x93NUMPY" and sys.byteorder == "little", f"{path.name}: {key}"
    size = 2 if raw[6] == 1 else 4
    n = int.from_bytes(raw[8 : 8 + size], "little")
    header = raw[8 + size : 8 + size + n].decode("latin1")
    shape = re.search(r"'shape': \((\d+),\)", header)
    assert "'descr': '<f8'" in header and "'fortran_order': False" in header and shape, f"{path.name}: {key}"  # fmt: skip
    values = array("d", raw[8 + size + n :])
    assert len(values) == int(shape.group(1)), f"{path.name}: {key}"
    return list(values)


def _quantile(v: list[float], q: float) -> float:
    """numpy's default (linear) quantile."""
    s = sorted(v)
    h = (len(s) - 1) * q
    lo = math.floor(h)
    return s[lo] + (h - lo) * (s[min(lo + 1, len(s) - 1)] - s[lo])


def _tenths(rel: list[float], b: list[float]) -> list[float]:
    """Mean benefit in each tenth of reliability, as Supplementary Fig. 2c draws it."""
    import bisect

    cuts = [_quantile(rel, j * 0.1) for j in range(10)] + [_quantile(rel, 1.0)]
    idx = [min(max(bisect.bisect_right(cuts, x) - 1, 0), 9) for x in rel]
    return [
        sum(v for v, k in zip(b, idx, strict=True) if k == j) / idx.count(j)
        for j in range(10)
    ]


def _scored(screen: str) -> list[bool]:
    with open(P / f"analysis/gates/G9_{screen}.tsv") as f:
        return [row["scored"] == "True" for row in csv.DictReader(f, delimiter="\t")]


def _inside(ci: list[float], margin: float) -> bool:
    return -margin < ci[0] and ci[1] < margin


def stage5() -> dict:
    r = load("analysis/results/primary.json")
    log = [json.loads(x) for x in (RES / "logs/primary.log").read_text().splitlines() if x.startswith("{")]  # fmt: skip
    assert _sha(RES / "primary.json") == log[-1]["sha256"], "primary.json is not the file that the primary run wrote"  # fmt: skip
    sec = {n: load(f"analysis/results/secondary/{n}.json") for n in SECONDARY_ITEMS}
    assert not any(v.get("cut") for v in sec.values()), "a secondary item was cut"
    fp, ph = sec["from_primary"], load("analysis/results/secondary/posthoc_least_reliable.json")  # fmt: skip
    assert fp["check_against_primary"]["all_match"], "the secondary code read the primary results differently"  # fmt: skip
    assert ph["posthoc"] and all(ph["registered_version_reproduced"].values()), "post-hoc check"  # fmt: skip
    S, B = S4_SCREENS, r["B"]["estimate"]
    npz = {s: RES / f"primary_{s}.npz" for s in S}
    scored = {s: _scored(s) for s in S}
    d: dict = {"knockdowns": sum(r["genes"].values()), "scored": sum(r["scored"].values()),
               "hours": log[-1]["seconds"] / 3600, "rq1_lost": 1 - r["RQ1"]["retained_share"]["estimate"],
               "r0_min": min(r["RQ1"]["r0"].values()), "r0_max": max(r["RQ1"]["r0"].values()),
               "rq2_share": -r["RQ2"]["estimate"] / B,
               "lacking_min": min(r["RQ1"]["genes_lacking_neighbours"].values()),
               "lacking_max": max(r["RQ1"]["genes_lacking_neighbours"].values())}  # fmt: skip
    early = r["RQ2"]["without_genes_lacking_early_pairs_secondary"][
        "genes_lacking_early_pairs"
    ]
    d |= {"no_early_min": min(early.values()), "no_early_max": max(early.values())}
    # benefit of each screen, the mean over its scored genes; delta times it is the screen's own margin
    d["B_screen"] = {}
    for s in S:
        b = [x for x, k in zip(_npy(npz[s], "b_full"), scored[s], strict=True) if k]
        d["B_screen"][s] = sum(b) / len(b)
        assert abs(r["delta"] * d["B_screen"][s] - sec["pc8_screens"][s]["margin"]) < 1e-6, f"margin of {s}"  # fmt: skip
    assert (
        abs(sum(d["B_screen"].values()) / len(S) - B) < 1e-6
    ), "B is the mean of the screens"
    d["B_min"], d["B_max"] = min(d["B_screen"].values()), max(d["B_screen"].values())
    # rank of each screen's uncalibrated RQ2 and RQ3 contrast among its own block placebos (1 = lowest)
    d["rank"] = {}
    for q in ("RQ2", "RQ3"):
        pl = {s: _npy(npz[s], f"placebo_{q}") for s in r[q]["screens"]}
        ps = r[q]["per_screen"]
        for s, p in pl.items():
            assert len(p) == r[q]["placebos"] and abs(sum(p) / len(p) - ps[s]["placebo_mean"]) < 1e-6, f"placebos of {q} in {s}"  # fmt: skip
        d["rank"][q] = {
            s: 1 + sum(x < ps[s]["uncalibrated"] for x in p) for s, p in pl.items()
        }
        pooled = [sum(col) / len(col) for col in zip(*pl.values(), strict=True)]
        unc = sum(ps[s]["uncalibrated"] for s in pl) / len(pl)
        assert 1 + sum(x < unc for x in pooled) == r[q]["rank_among_placebos"], f"pooled rank of {q}"  # fmt: skip
    margin = {s: sec["pc8_screens"][s]["margin"] for s in S}
    d["k562_margin"] = margin["k562_gw"]
    d["rq3_inside"] = [
        s for s in S if _inside(r["RQ3"]["per_screen"][s]["ci95"], margin[s])
    ]
    # PC8 at each screen's own size: which plantings moved the contrast beyond the margin
    pc8, configs = sec["pc8_screens"], (
        "new:1",
        "new:3",
        "new:10",
        "copied:3",
        "copied:10",
    )
    d["pc8_beyond"] = {q: {s: [c for c in configs if pc8[s][q][c]["beyond_margin"]] for s in S} for q in ("RQ2", "RQ3")}  # fmt: skip
    strongest = {s: min(pc8[s]["RQ2"][c]["mean_planted_minus_placebo_mean"] for c in configs) for s in S}  # fmt: skip
    share = [r["RQ2"]["per_screen"][s]["estimate"] / strongest[s] for s in S if r["RQ2"]["per_screen"][s]["estimate"] < 0]  # fmt: skip
    d["rq2_of_planted_min"], d["rq2_of_planted_max"] = min(share), max(share)
    rv = sec["rq2_versions"]["per_screen"]
    d["sd_pairs_min"] = min(rv[s]["second_dating_pairs_removed"] for s in S)
    d["sd_pairs_max"] = max(rv[s]["second_dating_pairs_removed"] for s in S)
    g10 = {s: CTX["s4"][s]["g10"] for s in S}
    for q in ("RQ2", "RQ3"):
        d[f"{q}_pairs_min"] = min(g10[s][q]["pairs_removed"] for s in S)
        d[f"{q}_pairs_max"] = max(g10[s][q]["pairs_removed"] for s in S)
        d[f"{q}_genes_min"] = min(
            g10[s][q]["genes_losing_a_term"] / r["genes"][s] for s in S
        )
        d[f"{q}_genes_max"] = max(
            g10[s][q]["genes_losing_a_term"] / r["genes"][s] for s in S
        )
    d["own_paper_pairs"] = sum(rv[s]["own_papers_pairs_removed"] for s in S)
    # the secondary versions of B, theta1 and theta3 (Figs 5 and 6)
    st, me, pr = sec["settings"], sec["metrics"], sec["predictors"]
    t1 = {"corum": sec["corum"]["theta1"]} | {k: st[k]["theta1"] for k in SETTINGS}
    t1 |= {k: me[k]["theta1"] for k in ("top20", "component_removed", "retrieval")}
    t1 |= {k: pr[k]["theta1"] for k in ("P1", "P2")}
    t1 |= {k: fp[k]["theta1"] for k in ("reliability_weighted", "attenuation_corrected", "without_least_reliable_screen")}  # fmt: skip
    same_units = {k: v for k, v in t1.items() if k not in ("top20", "component_removed", "retrieval")}  # fmt: skip
    d["t1"] = {"n": len(t1), "positive": sum(v["estimate"] > 0 for v in t1.values()),
               "ci_above": sum(v["ci95"][0] > 0 for v in t1.values()), "ci_below": sum(v["ci95"][1] < 0 for v in t1.values()),
               "top3": sorted(same_units, key=lambda k: -same_units[k]["estimate"])[:3],
               "lowest": min(same_units, key=lambda k: same_units[k]["estimate"])}  # fmt: skip
    bv = [st[k]["B"] for k in SETTINGS] + [
        me[k]["B"] for k in ("top20", "component_removed", "retrieval")
    ]
    bv += [pr[k]["B"] for k in ("P1", "P2")] + [fp[k]["B"] for k in ("reliability_weighted", "attenuation_corrected", "without_least_reliable_screen")]  # fmt: skip
    d["B_versions"], d["B_versions_above"] = len(bv), sum(v["ci95"][0] > 0 for v in bv)
    rc = sec["rq3_controls"]
    t3 = {k: rc[k]["calibrated"]["ci95_widened"] for k in ("same_aspect", "unmatched")}
    t3 |= {"block_placebos": rc["block_placebos"]["ci95"], "cluster_disjoint": sec["cluster_disjoint"]["theta3"]["calibrated"]["ci95_widened"]}  # fmt: skip
    t3 |= {k: st[k]["theta3"]["calibrated"]["ci95_widened"] for k in SETTINGS}
    t3 |= {k: pr[k]["theta3"]["calibrated"]["ci95_widened"] for k in ("P1", "P2")}
    t3["without_least_reliable_screen"] = fp["without_least_reliable_screen"]["theta3"][
        "ci95"
    ]
    d["t3"] = {"n": len(t3), "inside": sum(_inside(v, r["RQ3"]["margin"]) for v in t3.values()),
               "outside": [k for k, v in t3.items() if not _inside(v, r["RQ3"]["margin"])]}  # fmt: skip
    # RQ4: the secondary versions of theta4, and how many of their intervals exclude zero
    t4 = {k: fp["RQ4"][k] for k in fp["RQ4"]} | {k: st[k]["theta4"] for k in SETTINGS}
    t4 |= {k: pr[k]["theta4"] for k in ("P1", "P2")}
    t4 |= {k: me[k]["theta4"] for k in ("top20", "component_removed", "retrieval")}
    t4 |= {"cluster_disjoint": sec["cluster_disjoint"]["theta4"],
           "without_least_reliable_screen": fp["without_least_reliable_screen"]["theta4"]}  # fmt: skip
    d["t4"] = {"n": len(t4), "excludes_zero": sum(v["ci95"][0] > 0 or v["ci95"][1] < 0 for v in t4.values()),
               "above": sum(v["ci95"][0] > 0 for v in t4.values())}  # fmt: skip
    # within-gene thinning: the share of the compared genes left with no training neighbour at one term (Fig. 7c)
    th = sec["thinning"]
    for tag, key in (("0.1", "fallback1_tau01"), ("0", "fallback1_tau0")):
        num = den = 0.0
        for s in S:
            terms = [round(2**v - 1) for v in _npy(npz[s], "x")]
            fb = _npy(RES / f"secondary/thinning_{s}_tau{tag}.npz", "fallback_1")
            m = [k and t > 1 for k, t in zip(scored[s], terms, strict=True)]
            lvl = th[f"tau={tag}"]["1"]
            assert (
                sum(m) == lvl["genes_compared"][s]
            ), f"thinning: genes compared in {s}"
            assert abs(sum(f for f, k in zip(fb, scored[s], strict=True) if k) - lvl["fallback_thinned"][s]) < 1e-6, f"thinning: fallback in {s}"  # fmt: skip
            num, den = num + sum(f for f, k in zip(fb, m, strict=True) if k), den + sum(
                m
            )
        d[key] = num / den
    # RQ5: the order of the methods under each evaluation
    q5 = sec["rq5"]
    so, ro = q5["standard"]["order"], q5["restricted"]["order"]
    pairs = [(a, b) for i, a in enumerate(so) for b in so[i + 1 :]]
    d["rq5_pairs"], d["rq5_changed"] = len(pairs), [p for p in pairs if ro.index(p[0]) > ro.index(p[1])]  # fmt: skip
    d["rq5_spearman"] = 1 - 6 * sum((so.index(m) - ro.index(m)) ** 2 for m in so) / (len(so) * (len(so) ** 2 - 1))  # fmt: skip
    drop = {m: 1 - q5["restricted"][m]["estimate"] / q5["standard"][m]["estimate"] for m in ("na", "kr", "p2")}  # fmt: skip
    d["rq5_drop"], d["rq5_drop_min"], d["rq5_drop_max"] = drop, min(drop.values()), max(drop.values())  # fmt: skip
    # reliability: the benefit of the most and least reliable tenth of each screen's scored genes
    d["rel_higher"] = []
    for s in S:
        rel = _npy(RES / f"secondary/from_primary_{s}.npz", "reliability")
        b = _npy(npz[s], "b_full")
        m = _tenths(
            [x for x, k in zip(rel, scored[s], strict=True) if k],
            [x for x, k in zip(b, scored[s], strict=True) if k],
        )
        if m[-1] > m[0]:
            d["rel_higher"].append(s)
    d["rq4_ci_share"] = max(abs(c) for c in r["RQ4"]["ci95"]) / B
    d["g10_matched_gap_max"] = max(
        g10[s]["RQ2"]["matched_removal_sensitivity"]["relative_gap"] for s in S
    )
    # papers behind each restriction (plan section 3.13), a registered reporting item produced late
    pp = load("analysis/results/secondary/papers_per_restriction.json")
    assert (
        pp["sizes_equal_gate_G10"] and not pp["outcomes_read"]
    ), "papers per restriction"
    q2, q3 = pp["RQ2"]["per_screen"], pp["RQ3"]["per_screen"]
    d["pp"] = {"rq2_papers_min": min(q2[s]["papers"] for s in S), "rq2_papers_max": max(q2[s]["papers"] for s in S),
               "rq3_papers_min": min(q3[s]["papers"] for s in S), "rq3_papers_max": max(q3[s]["papers"] for s in S),
               "rq2_largest_max": max(q2[s]["share_of_largest"] for s in S),
               "rq3_largest_max": max(q3[s]["share_of_largest"] for s in S),
               "largest_max": max(v["share_of_largest"] for qq in (q2, q3) for v in qq.values()),
               "rq2_nopaper_min": min(q2[s]["pairs_without_a_paper"] / q2[s]["pairs"] for s in S),
               "rq2_nopaper_max": max(q2[s]["pairs_without_a_paper"] / q2[s]["pairs"] for s in S),
               "rq2_other_min": min(q2[s]["share_of_largest_other_reference"] for s in S),
               "rq2_other_max": max(q2[s]["share_of_largest_other_reference"] for s in S),
               "rq2_other_iea": all(set(q2[s]["largest_other_reference_codes"]) == {"IEA"} for s in S),
               "rq3_nopaper": sum(q3[s]["pairs_without_a_paper"] for s in S)}  # fmt: skip
    # the provenance card (plan section 3.12, Supplementary Data 1), a registered reporting item produced
    # late: made from the logged primary output, its screens' benefits are the ones above
    card = load("analysis/results/provenance_card.json")
    assert (
        card["code"]["primary_json_sha256"] == log[-1]["sha256"]
    ), "card: primary output"
    assert all(abs(card["screens"][s]["results"]["B"] - d["B_screen"][s]) < 1e-6 for s in S), "card: B"  # fmt: skip
    rows = (RES / "provenance_card_genes.tsv").read_text().splitlines()
    assert len(rows) - 1 == sum(
        r["genes"].values()
    ), "card: one row per gene of each screen"
    d["card_rows"] = len(rows) - 1
    # figures the manuscript reports that no result file held (reporting_extras.py, 2026-12-19)
    ex = load("analysis/results/reporting_extras.json")
    assert ex["overlap"]["per_screen"] == r["genes"], "extras: gene lists"
    assert all(abs(ex["benefit_per_screen"][s] - d["B_screen"][s]) < 1e-6 for s in S), "extras: B"  # fmt: skip
    assert ex["secondary"]["ran"] == len(SECONDARY_ITEMS), "extras: secondary items"
    d["ex"] = ex
    # the reproduction from a clean copy (plan section 3.15), written by compare_reproduction.py when
    # the reproduction run ends. Absent until it has run, so the manuscript reports it only then.
    if (RES / "reproduction.json").exists():
        rp = load("analysis/results/reproduction.json")
        assert rp["primary_json_sha256"]["project"] == log[-1]["sha256"], "reproduction: the project's own primary output"  # fmt: skip
        same = ("identical", "within_tolerance")
        d["repro"] = rp | {
            "commit_short": rp["commit"][:7],
            "files_same": sum(v["status"] in same for v in rp["result_files"].values()),
            "files_total": len(rp["result_files"]),
            "gates_same": sum(v["status"] in same for v in rp["gate_files_rewritten"].values()),  # fmt: skip
            "gates_total": len(rp["gate_files_rewritten"]),
            "steps": len(rp["step_exit_codes"]),
            "tests_passed": int(re.match(r"(\d+) passed", rp["tests"] or "").group(1)),
        }
        assert d["repro"]["files_same"] == d["repro"]["files_total"], "reproduction: a result file differs"  # fmt: skip
        assert d["repro"]["gates_same"] == d["repro"]["gates_total"], "reproduction: a gate file differs"  # fmt: skip
        assert rp["primary_json_identical"], "reproduction: the primary output differs"
    # the share of the benefit lost under cluster hold-out, with the interval of the retained share
    rs = r["RQ1"]["retained_share"]
    d |= {"rq1_lost_lo": 1 - rs["ci95"][1], "rq1_lost_hi": 1 - rs["ci95"][0]}
    # K562's own time contrast against its own margin (the pooled estimate hides it)
    k = "k562_gw"
    d["k562_theta2_margins"] = abs(r["RQ2"]["per_screen"][k]["estimate"]) / sec["pc8_screens"][k]["margin"]  # fmt: skip
    d["rq2_pooled_margins"] = abs(r["RQ2"]["estimate"]) / r["RQ2"]["margin"]
    d["rq2_margin_times_delta"] = (
        r["RQ2"]["smallest_margin_declaring_equivalence"] / r["delta"]
    )
    assert (
        d["k562_theta2_margins"] > d["rq2_pooled_margins"]
    ), "K562's own contrast is the larger"
    return {"r": r, "sec": sec, "ph": ph, "d": d}


def check_results(x: dict) -> None:
    """Sentences of the manuscript that a changed result would make false."""
    r, sec, ph, d = x["r"], x["sec"], x["ph"], x["d"]
    fp, rv, S = sec["from_primary"], sec["rq2_versions"], S4_SCREENS
    ps = {q: r[q]["per_screen"] for q in ("RQ1", "RQ2", "RQ3", "RQ4")}
    assert (
        CTX["audit"]["restricts_date"] == 0
    ), "audit: no paper restricts its knowledge by date"
    assert r["family"] == {"RQ1": True, "RQ2": False, "RQ3": True, "RQ4": True} and r["B"]["simultaneous"][0] > 0, "family, B"  # fmt: skip
    assert min(d["B_screen"], key=d["B_screen"].get) == "k562_gw" and max(d["B_screen"], key=d["B_screen"].get) == "hepg2", "B per screen"  # fmt: skip
    assert d["B_versions_above"] == d["B_versions"], "B: every version above zero"
    # RQ1
    q = r["RQ1"]
    assert (
        q["decision"] == "undecided" and q["ci95"][0] > 0 > q["simultaneous"][0]
    ), "RQ1: undecided"
    assert r["holm_for_comparison"]["RQ1"] < 0.05, "RQ1: Holm would reject"
    assert all(
        v["estimate"] > 0 for v in ps["RQ1"].values()
    ), "RQ1: positive in every screen"
    assert [s for s in S if ps["RQ1"][s]["ci95"][0] > 0] == ["k562_gw", "jurkat"], "RQ1: per-screen intervals"  # fmt: skip
    rs = fp["retained_share_rq1"]
    assert [s for s in S if rs[s]["estimate"] > rs[s]["r0"]] == ["k562_gw"], "RQ1: retained share against r0"  # fmt: skip
    assert (
        d["t1"]["positive"] == d["t1"]["n"] and d["t1"]["ci_below"] == 0
    ), "RQ1: versions"
    assert d["t1"]["top3"] == ["corum", "P1", "P2"] and d["t1"]["lowest"] == "tau=0.2", "RQ1: largest and smallest versions"  # fmt: skip
    # RQ2: estimate only
    q = r["RQ2"]
    assert (
        not q["in_family"]
        and q["decision"] == "undecided"
        and q["rank_among_placebos"] == 1
    ), "RQ2"
    assert (
        q["ci95"][1] < 0 and q["simultaneous"][1] < 0 and q["estimate"] < -q["margin"]
    ), "RQ2 intervals"
    assert q["simultaneous_plus_margin"][1] > 0 and q["simultaneous_minus_margin"][1] < 0, "RQ2: neither inside nor below"  # fmt: skip
    assert d["rank"]["RQ2"] == {
        "rpe1": 1,
        "k562_gw": 1,
        "hepg2": 1,
        "jurkat": 21,
    }, "RQ2: ranks per screen"
    assert [s for s in S if ps["RQ2"][s]["ci95"][1] < 0] == ["rpe1", "k562_gw", "hepg2"] and ps["RQ2"]["jurkat"]["estimate"] > 0, "RQ2 per screen"  # fmt: skip
    assert all(d["pc8_beyond"]["RQ2"][s] == ["new:1", "new:3", "new:10", "copied:3", "copied:10"] for s in S), "PC8 RQ2"  # fmt: skip
    g = fp["theta2_by_date_group"]
    assert g["replogle"]["decision"] == "below" and g["nadig"]["decision"] == "undecided", "RQ2 date groups"  # fmt: skip
    v21 = rv["dated_2021"]
    a, b = (
        v21["calibrated"]["estimate"],
        v21["registered_dating_same_screens"]["calibrated"]["estimate"],
    )
    assert a < b < 0 and abs(a - g["replogle"]["estimate"]) < abs(a - g["nadig"]["estimate"]), "RQ2 dated 2021"  # fmt: skip
    assert v21["estimate"] < v21["registered_dating_same_screens"]["estimate"] < 0, "RQ2 dated 2021, uncalibrated"  # fmt: skip
    assert (
        rv["second_dating"]["ci95"][0] < 0 < rv["second_dating"]["ci95"][1]
    ), "RQ2 second dating"
    assert not any(CTX["s4"][s]["g10"]["RQ2"]["matched_removal_sensitivity"]["within"] for s in S), "G10: the matched removal fails"  # fmt: skip
    assert d["own_paper_pairs"] == 0 and rv["U_own_papers_removed"]["estimate"] == rv["U_registered"]["estimate"], "own papers"  # fmt: skip
    # RQ3
    q = r["RQ3"]
    assert q["decision"] == "inside" and q["claim"].startswith("H3") and _inside(q["simultaneous"], q["margin"]), "RQ3"  # fmt: skip
    assert d["rq3_inside"] == [
        "rpe1",
        "hepg2",
        "jurkat",
    ], "RQ3: inside each screen's margin"
    k = ps["RQ3"]["k562_gw"]["ci95"]
    assert k[0] > -d["k562_margin"] and k[1] > d["k562_margin"], "RQ3: K562 past its margin on the positive side"  # fmt: skip
    assert d["t3"]["outside"] == ["propagated"], "RQ3: versions"
    prop = sec["settings"]["propagated"]["theta3"]["calibrated"]
    assert prop["estimate"] > 0 and prop["ci95_widened"][1] > q["margin"] > prop["ci95_widened"][0], "RQ3 propagated"  # fmt: skip
    pc8 = d["pc8_beyond"]["RQ3"]
    assert len(pc8["rpe1"]) == len(pc8["k562_gw"]) == 5 and pc8["hepg2"] == pc8["jurkat"] == ["copied:3"], "PC8 RQ3"  # fmt: skip
    # RQ4
    q = r["RQ4"]
    assert (
        q["decision"] == "undecided" and q["claim"] == "no detectable dependence"
    ), "RQ4"
    assert [s for s in S if ps["RQ4"][s]["estimate"] > 0] == ["rpe1"], "RQ4 per screen"
    f4 = fp["RQ4"]
    assert f4["unadjusted"]["ci95"][0] < 0 < f4["unadjusted"]["ci95"][1] and f4["x_counted_in_pre_screen_release"]["ci95"][0] < 0, "RQ4 versions"  # fmt: skip
    assert f4["adjusted_also_for_closeness"]["ci95"][0] > 0 and sec["predictors"]["P1"]["theta4"]["ci95"][0] > 0, "RQ4: closeness, P1"  # fmt: skip
    assert CTX["g"]["datasets"]["replogle_k562"]["attention"]["spearman_terms_vs_max_jaccard"] < 0, "RQ4: terms against closeness"  # fmt: skip
    for tau in ("tau=0", "tau=0.1"):
        est = [sec["thinning"][tau][str(n)]["estimate"] for n in (1, 2, 4, 8, 16, 32)]
        assert all(e < 0 for e in est) and est == sorted(est), f"thinning {tau}: a loss at every level, largest at one term"  # fmt: skip
    # RQ5
    assert d["rq5_changed"] == [("na", "p2")] and sec["rq5"]["standard"]["order"][0] == sec["rq5"]["restricted"]["order"][0] == "kr", "RQ5"  # fmt: skip
    assert min(d["rq5_drop"], key=d["rq5_drop"].get) == "kr" and max(d["rq5_drop"], key=d["rq5_drop"].get) == "na", "RQ5 drops"  # fmt: skip
    # reliability and the post-hoc check
    pb, sh = ph["rule_of_the_secondary_plan"]["median_reliability"], ph["rule_of_G7_as_registered"]["median_reliability"]  # fmt: skip
    assert all(
        pb[s] > sh[s] for s in ("hepg2", "jurkat")
    ), "reliability: pseudobulk above split-half"
    assert ph["rule_of_the_secondary_plan"]["screen_left_out"] == "k562_gw" and ph["without"]["screen_left_out"] == "jurkat", "least reliable"  # fmt: skip
    w = ph["without"]
    assert w["B"]["ci95"][0] > 0 and w["theta1"]["ci95"][0] > 0 and w["theta2"]["ci95"][1] < 0 and w["theta3"]["decision"] == "inside", "post hoc"  # fmt: skip
    assert w["theta4"]["ci95"][0] < 0 < w["theta4"]["ci95"][1] and r["RQ4"]["ci95"][0] < 0 < r["RQ4"]["ci95"][1], "post hoc: theta4"  # fmt: skip
    assert d["rel_higher"] == [
        "rpe1",
        "hepg2",
        "jurkat",
    ], "benefit rises with reliability except in K562"
    # papers behind the restrictions: many papers, none large; RQ2's largest reference without a paper
    # is electronic annotation; every RQ3 pair has a paper
    pp = d["pp"]
    assert pp["largest_max"] < 0.05 and pp["rq2_papers_min"] > 100 and pp["rq3_papers_min"] > 100, "papers"  # fmt: skip
    assert pp["rq2_other_iea"] and pp["rq3_nopaper"] == 0 and 0.4 < pp["rq2_nopaper_min"] and pp["rq2_nopaper_max"] < 0.6, "papers: references without one"  # fmt: skip
    # the screens share most of their genes, which is why one bootstrap draw is applied across them;
    # both matched controls passed gate G10 with room; the null term of B is small beside B
    ex = d["ex"]
    assert ex["overlap"]["in_more_than_one_screen"] > ex["overlap"]["union"] / 2, "overlap: most genes shared"  # fmt: skip
    assert max(ex["g10"][q]["largest"] for q in ("RQ2", "RQ3")) < 0.05, "G10 balance"
    assert 0 < ex["null_skill"]["approximate_null_skill"] < 0.1 * r["B"]["estimate"] + 0.01, "null skill small"  # fmt: skip
    assert ex["secondary"]["planned"] == ex["secondary"]["ran"] + ex["secondary"]["dropped"], "secondary total"  # fmt: skip


if any((P / "src" / n).exists() for n in ("05_manuscript.md", "05_manuscript.tex")):
    CTX["res"] = stage5()
    check_results(CTX["res"])


check_claims()


# The manuscript is rendered with minus signs and with citations that carry no reading level in the text;
# its reference list keeps them.
MANUSCRIPT = ("05_manuscript.md",)
STYLE: dict = {"minus": False, "levels": True, "family_first": False, "suffix": None}


def number(m: re.Match) -> str:
    path, _, spec = m.group(1).partition("|")
    v = CTX
    for part in path.split("."):
        part = part.replace("~", ".")
        v = v[int(part)] if isinstance(v, list) else v[part]
    out = format(v, spec) if spec else str(v)
    return (
        out.replace("-", "\u2212")
        if STYLE["minus"] and isinstance(v, (int, float))
        else out
    )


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
    suffix = SUFFIX if STYLE["suffix"] is None else STYLE["suffix"]
    return REFS[key]["year"] + suffix.get(key, "")


def level(key: str) -> str:
    return EV[key]["reading"] if key in EV else "R"


def preprint(r: dict) -> bool:
    return r["id"].startswith("arXiv") or r.get("type") == "posted-content"


def _cited_name(key: str, i: int) -> str:
    """'Family, I. I.' for the manuscript's reference list; a group author stays as it is."""
    r = REFS[key]
    name = r["authors"][i]
    fams = r.get("families") or []
    if i == 0 and key in FAMILY:
        fam = FAMILY[key]
    elif i < len(fams):
        fam = fams[i]
    else:
        fam = name.split()[-1]
    given = name[: -len(fam)].strip() if name.endswith(fam) else ""
    if not given:
        return fam
    words = given.replace(".", " ").split()
    initials = " ".join("-".join(p[0] + "." for p in w.split("-") if p) for w in words)
    return f"{fam}, {initials}"


def entry(key: str) -> str:
    r = REFS[key]
    au = r["authors"]
    if STYLE["family_first"]:  # the manuscript: family names first, with initials
        shown = [_cited_name(key, i) for i in range(min(6, len(au)))]
    else:
        shown = au[:6]
    names = ", ".join(shown) + (" et al." if len(au) > 6 else "")
    link = (
        f"https://arxiv.org/abs/{r['id'][6:]}"
        if r["id"].startswith("arXiv")
        else f"https://doi.org/{r['id']}"
    )
    vol = f" {r['volume']}" if r.get("volume") else ""
    pages = f", {r['pages']}" if r.get("pages") else ""
    tag = " Preprint." if preprint(r) else ""
    return f"- {names} ({year(key)}). {r['title'].rstrip('.')}. *{r['venue']}*{vol}{pages}.{tag} <{link}> [{level(key)}]"


FIG = re.compile(r"\{\{(s?fig):([a-z0-9_]+)\}\}")
LEGEND = re.compile(r"\*\*(?:Supplementary )?Figure \{\{(s?fig):([a-z0-9_]+)\}\}\.")


def number_figures(t: str) -> str:
    """Number the figures, and apart from them the supplementary figures, in the order of their
    first callout in the text: {{fig:name}} and {{sfig:name}}. A figure is an image paragraph
    followed by its legend, "**Figure {{fig:name}}. ...". It must stand after its first callout,
    in the order of the numbers; main figures in the text, supplementary ones after the heading
    "## Supplementary information". Callouts in legends do not set numbers."""
    paras = t.split("\n\n")
    first: dict[str, dict[str, int]] = {"fig": {}, "sfig": {}}
    placed: dict[str, dict[str, int]] = {"fig": {}, "sfig": {}}
    for i, p in enumerate(paras):
        m = LEGEND.match(p)
        if m:
            kind, name = m.groups()
            assert paras[i - 1].startswith(
                "!["
            ), f"{name}: the legend follows its image"
            assert name not in placed[kind], f"{name}: placed once"
            placed[kind][name] = i
        elif not p.startswith("!["):
            for kind, name in FIG.findall(p):
                first[kind].setdefault(name, i)
    supp = paras.index("## Supplementary information")
    num: dict[str, dict[str, int]] = {}
    for kind, order in first.items():
        assert set(order) == set(
            placed[kind]
        ), f"{kind}: every figure cited in the text"
        assert sorted(placed[kind], key=placed[kind].get) == list(
            order
        ), f"{kind}: in callout order"
        for name, at in order.items():
            assert placed[kind][name] > at, f"{name}: after its first callout"
            assert (placed[kind][name] > supp) == (
                kind == "sfig"
            ), f"{name}: main or supplement"
        num[kind] = {name: n for n, name in enumerate(order, 1)}
    assert all(
        name in num[kind] for kind, name in FIG.findall(t)
    ), "every callout is a figure"
    return FIG.sub(lambda m: str(num[m.group(1)][m.group(2)]), t)


def render(src: Path) -> str:
    manuscript = src.name in MANUSCRIPT
    STYLE.update(
        minus=manuscript, levels=not manuscript, family_first=manuscript, suffix=None
    )
    t = src.read_text()
    if manuscript:
        t = number_figures(t)
    t = re.sub(r"<<([^>]+)>>", number, t)
    if manuscript:  # a/b suffixes only among the works that this document cites
        cited = sorted({k for k in re.findall(r"@([a-z][a-z0-9_]+)", t) if k in REFS})
        STYLE["suffix"] = {}
        for lab in {_label(k) for k in cited}:
            same = [k for k in cited if _label(k) == lab]
            if len(same) > 1:
                STYLE["suffix"] |= {k: chr(97 + i) for i, k in enumerate(same)}
    used: dict[str, None] = {}

    def group(m: re.Match) -> str:
        out = []
        for k in re.findall(r"@([a-z0-9_]+)", m.group(1)):
            used.setdefault(k)
            out.append(
                f"{family(k)}, {year(k)}"
                + (f" [{level(k)}]" if STYLE["levels"] else "")
            )
        return "(" + "; ".join(out) + ")"

    def narrative(m: re.Match) -> str:
        k = m.group(1)
        used.setdefault(k)
        return f"{family(k)} ({year(k)})" + (
            f" [{level(k)}]" if STYLE["levels"] else ""
        )

    t = re.sub(r"\[(@[^\]]+)\]", group, t)
    t = re.sub(r"(?<![\w@/.])@([a-z][a-z0-9_]+)", narrative, t)
    if STYLE["levels"]:
        refs = "\n".join(sorted((entry(k) for k in used), key=lambda e: e.lower()))
    else:  # the manuscript: by family name, then year
        refs = "\n".join(
            entry(k) for k in sorted(used, key=lambda k: (family(k).lower(), year(k)))
        )
    head = f"<!-- Generated by paper/build.py from paper/src/{src.name}. Edit the source, not this file. -->\n\n"
    if not used:
        return f"{head}{t.rstrip()}\n"
    note = ("Every entry was resolved against Crossref or arXiv (`literature/references.json`). Reading level: F full text, "
            "P full text obtained and relevant parts read, A abstract only, R record verified, cited for existence or definition only.")  # fmt: skip
    block = f"## References\n\n{note}\n\n{refs}\n"
    if (
        manuscript and "\n## References\n" in t
    ):  # the list goes where the source has its heading
        before, after = t.split("\n## References\n", 1)
        return f"{head}{before.rstrip()}\n\n{block}\n{after.strip()}\n"
    return f"{head}{t.rstrip()}\n\n{block}"


TEX_REF = re.compile(r"\\(?:s?fig|tab)ref(?:\[[a-z]*\])?\{((?:s?fig|tab):[a-z0-9_]+)\}")
TEX_FIG = re.compile(r"\\fittedfigure(?:\[[a-z]*\])?\{([^}]*)\}\{(s?fig:[a-z0-9_]+)\}")
TEX_CITE = re.compile(r"\\cite[pt]?\*?\{([^}]*)\}")


def _argument_end(t: str, i: int) -> int:
    """The index just past the {...} argument that opens at t[i]."""
    depth = 0
    for j in range(i, len(t)):
        depth += {"{": 1, "}": -1}.get(t[j], 0)
        if depth == 0:
            return j + 1
    raise ValueError("unbalanced braces")


def check_tex_figures(body: str) -> None:
    """LaTeX numbers figures in the order in which they stand. Each must stand after its first
    callout in the text (callouts in legends do not count), so that the numbers follow the order
    of first citation; supplementary figures stand after \supplementaryfigures."""
    spans, placed = [], {}
    for m in TEX_FIG.finditer(body):
        spans.append((m.start(), _argument_end(body, m.end())))
        placed[m.group(2)] = m.start()
    start, end = body.index("\\begin{table}"), body.index("\\end{table}")
    spans.append((start, end))
    placed["tab:results"] = start
    first: dict[str, int] = {}
    for m in TEX_REF.finditer(body):
        if not any(a <= m.start() < b for a, b in spans):
            first.setdefault(m.group(1), m.start())
    cited = {m.group(1) for m in TEX_REF.finditer(body)}
    assert cited <= set(placed), f"callouts without a figure: {cited - set(placed)}"
    assert set(first) == set(
        placed
    ), f"never cited in the text: {set(placed) - set(first)}"
    supp = body.index("\\supplementaryfigures\n")
    for kind in ("fig", "sfig"):
        names = [n for n in placed if n.split(":")[0] == kind]
        assert sorted(names, key=placed.get) == sorted(
            names, key=first.get
        ), f"{kind} order"
        for n in names:
            assert placed[n] > first[n], f"{n}: after its first callout"
            assert (placed[n] > supp) == (kind == "sfig"), f"{n}: main or supplement"


def _tex_escape(s: str) -> str:
    return re.sub(r"([%&#_$])", r"\\\1", s)


def bib_entry(key: str) -> str:
    """A BibTeX record: up to six authors as "Family, I. I." (then "others", printed "et al."),
    the title protected from case changes, the DOI, or the arXiv link for an arXiv preprint.
    """
    r = REFS[key]
    names = []
    for i in range(min(6, len(r["authors"]))):
        fam, _, given = _cited_name(key, i).partition(", ")
        fam = f"{{{fam}}}" if " " in fam else fam
        names.append(f"{fam}, {given}" if given else fam)
    if len(r["authors"]) > 6:
        names.append("others")
    f = {
        "author": " and ".join(names),
        "title": "{" + _tex_escape(r["title"].rstrip(".")) + "}",
    }
    if r["id"].startswith("arXiv"):
        kind = "misc"
        f |= {
            "howpublished": _tex_escape(r["venue"]),
            "url": f"https://arxiv.org/abs/{r['id'][6:]}",
        }
    elif r.get("type") == "software":
        kind = "misc"
        f |= {"howpublished": _tex_escape(r["venue"]), "doi": r["id"]}
    else:
        kind = "article"
        f |= {"journal": _tex_escape(r["venue"])}
        if r.get("volume"):
            f["volume"] = r["volume"]
        if r.get("pages"):
            pages = r["pages"]
            # a range gets an en dash; an article number keeps its hyphens (U+2010, which
            # BibTeX's dashify leaves alone)
            one = pages.count("-") == 1
            f["pages"] = (
                pages.replace("-", "--") if one else pages.replace("-", "\u2010")
            )
        if r["id"]:  # a work with no DOI, such as a journal older than the DOI itself
            f["doi"] = r["id"]
    f["year"] = r["year"]
    # a note of the entry's own, where there is one, in place of the bare "Preprint"
    note = r.get("note") or ("Preprint" if preprint(r) else "")
    if note:
        f["note"] = _tex_escape(note)
    fields = ",\n".join(f"  {k} = {{{v}}}" for k, v in f.items())
    return f"@{kind}{{{key},\n{fields}\n}}"


def render_tex(src: Path, figures: bool = True) -> tuple[str, list[str]]:
    """The LaTeX source with its numbers filled in, and the cited keys in order of citation."""
    STYLE.update(minus=True, levels=False, family_first=True, suffix={})
    t = src.read_text()
    if figures:
        check_tex_figures(t[t.index("\\begin{document}") :])
    t = re.sub(r"<<([^>]+)>>", lambda m: _tex_escape(number(m)), t)
    keys = [k.strip() for m in TEX_CITE.finditer(t) for k in m.group(1).split(",")]
    keys = list(dict.fromkeys(keys))
    assert all(k in REFS for k in keys), "every cited key is in references.json"
    head = f"% Generated by paper/build.py from paper/src/{src.name}. Edit the source, not this file.\n"
    return head + t, keys


def write_latex(src: Path) -> None:
    """The LaTeX project paper/latex/: main.tex, references.bib and the figures that it uses."""
    out = P / "latex"
    tex, keys = render_tex(src)
    (out / "figures").mkdir(parents=True, exist_ok=True)
    (out / "main.tex").write_text(tex)
    bib = "\n\n".join(bib_entry(k) for k in keys)
    (out / "references.bib").write_text(
        f"% Generated by paper/build.py from paper/literature/references.json.\n\n{bib}\n"
    )
    body = tex[tex.index("\\begin{document}") :]
    for name, _ in TEX_FIG.findall(body):
        shutil.copyfile(
            P / "figures/out" / f"{name}.png", out / "figures" / f"{name}.png"
        )
    print(
        f"wrote latex/main.tex, latex/references.bib ({len(keys)} works) and latex/figures/"
    )


def write_supporting(src: Path, name: str) -> None:
    """A supporting-information document, rendered like the manuscript but standalone: the same
    placeholders are filled in, and it carries no figure of the manuscript and no citation.
    """
    out = P / "latex" / name
    tex, keys = render_tex(src, figures=False)
    assert not keys, f"{name} is standalone and cites no key by \\citep"
    out.write_text(tex)
    print(f"wrote latex/{out.name}")


# Deposited with step 2 of the registration (release v1.2.1) and identical to that deposit. Their
# reference lists are rendered from literature/references.json, so a later correction to any
# reference -- a year, a page range -- would rewrite a registered document without anyone asking
# for it. They are therefore not rendered again. A correction belongs in the manuscript, whose
# bibliography is not registered; to change one of these deliberately, take it out of this set and
# log the change in docs/DECISIONS.md as a deviation.
REGISTERED = {
    "01_literature_review.md",
    "02_gap_and_questions.md",
    "03_methodology.md",
    "04_addendum.md",
}


def main() -> None:
    tex = P / "src" / "05_manuscript.tex"
    for src in sorted((P / "src").glob("*.md")):
        if src.name == "05_manuscript.md" and tex.exists():
            print("skipped", src.name, "(superseded by src/05_manuscript.tex)")
            continue
        if src.name in REGISTERED:
            print("skipped", src.name, "(registered at step 2; see REGISTERED)")
            continue
        (P / src.name).write_text(render(src))
        print("wrote", src.name)
    if tex.exists():
        write_latex(tex)
    for src, name in (
        ("S1_text_reforms.tex", "S1_Text.tex"),
        ("S2_text_gates.tex", "S2_Text.tex"),
    ):
        supp = P / "src" / src
        if supp.exists():
            write_supporting(supp, name)


if __name__ == "__main__":
    main()
