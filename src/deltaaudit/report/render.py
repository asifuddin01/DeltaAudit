"""Write-up, site post and README results block: str.format templates filled from results/summary
(CLAUDE.md rule 4). A missing key fails the render; so does a result the prose no longer matches.
"""

import json
import re
from pathlib import Path

import pandas as pd
import yaml

from deltaaudit.eval.sensitivity import LABELS
from deltaaudit.report import figures, tables

OUTPUTS = {
    "writeup": "reports/writeup.md",
    "site_post": "reports/site_post.md",
    "readme": "README.md",
    "project_page": "reports/project_page/index.html",
    "project_details": "reports/project_page/details.md",
}
MARKS = ("<!-- results:start -->", "<!-- results:end -->")
HEADLINE = ["raw_r", "pspec_r", "mse", "centroid_acc", "pds"]
ALLOWED = re.compile(
    r"\b(?:19|20)\d\d\b"  # years
    r"|\b[A-Za-z][A-Za-z_-]*\d+[A-Za-z]*\b"  # identifiers: M1, C4, K562, raw_r20, H4a
    r"|^#+ [\d.]+|^\d+\. ",  # section and list numbering
    re.M,
)


def stray_numbers(template: str) -> list[str]:
    """Digits typed by hand in a template, outside placeholders, code, links, identifiers and the
    reference list."""
    t = template.split("## References")[0]
    t = re.sub(
        r"```.*?```|`[^`]*`|\{[^{}]*\}|<!--.*?-->|\(?https?://\S+|\]\([^)]*\)",
        " ",
        t,
        flags=re.S,
    )
    return re.findall(r"\S*\d\S*", ALLOWED.sub(" ", t))


def context(root: Path) -> dict:
    s = root / "results/summary"
    js = lambda n: json.loads((s / f"{n}.json").read_text())  # noqa: E731
    csv = lambda n: pd.read_csv(s / f"{n}.csv")  # noqa: E731

    def cfg(n: str) -> dict:
        return yaml.safe_load((root / f"configs/{n}.yaml").read_text())

    study, diag, dec = js("study"), js("diagnosis"), js("decisions")
    comps = csv("comparisons").fillna({"stratum": ""})
    mt, lad, sens, rungs = (
        csv("model_table"),
        csv("ladder"),
        csv("sensitivity"),
        cfg("ladder")["rungs"],
    )
    p, r = cfg("eval")["primary_dataset"], cfg("secondary")["replication_dataset"]
    cs = cfg("eval")["analysis_sets"]["primary"]

    def cmp(ds: str, set_name: str) -> dict:
        c = comps[
            (comps.dataset == ds)
            & (comps.analysis_set == set_name)
            & (comps.stratum == "")
        ]
        return {x["id"]: x for x in c.to_dict("records")}

    def verdict(v: bool) -> str:
        return "supported" if v else "not supported"

    lc, long = js("longcap"), csv("longcap")

    def long_rows(ds: str, st: str) -> dict:
        g = long[(long.dataset == ds) & (long.analysis_set == st)]
        return {x["id"]: x for x in g.to_dict("records")}

    words = {
        ds: {
            **{h: verdict(dec[ds][h]["supported"]) for h in ("H1", "H2", "H4a", "H4b")},
            "H3": dec[ds]["H3"]["status"],
        }
        for ds in (p, r)
    }
    x = sens.set_index(["analysis", "dataset", "analysis_set", "id"]).sort_index()

    def unchanged(an: str, ds: str, st: str) -> bool:
        g = x.loc[(an, ds, st)]
        return bool((g.verdict == g.ref_verdict).all())

    flips = diag[p][cs]["flipped_pairs_raw_vs_pspec"]
    hv = sens[sens.analysis.isin(["hvg_all", "hvg_train"])]
    overlap = re.search(r"share (\d+) genes", (s / "sensitivity.md").read_text())
    ctx = {
        "study": study, "P": study["datasets"][p], "R": study["datasets"][r], "w": words[p], "wr": words[r],
        "d": diag[p][cs], "da": diag[p]["all"], "dr": diag[r][cs], "dec": dec[p], "decr": dec[r],
        "best": diag[p]["best_learned"], "c": cmp(p, cs), "ca": cmp(p, "all"), "co": cmp(p, "out_of_panel"),
        "cr": cmp(r, cs), "dbl": cmp(r, "doubles"),
        "desc": js(f"{p}_descriptive"), "descr": js(f"{r}_descriptive"),
        "cov": js(f"{p}_go_coverage"), "covr": js(f"{r}_go_coverage"),
        "clusters": dec["n_clusters"], "n_clusters_primary": int(cmp(p, cs)["C1"]["cluster_n_clusters"]),
        "lc": lc, "lcm": lc["datasets"][p]["training"]["M2"], "e": long_rows(p, cs), "ea": long_rows(p, "all"),
        "er": long_rows(r, cs),
        "n_flips": len(flips), "flips": ", ".join(f"{a} vs {b}" for a, b in flips),
        "cap": study["datasets"][p]["runs_at_epoch_cap"]["M2"], "hvg_shared": int(overlap.group(1)),
        "hvg_n_min": int(hv[hv.analysis_set == cs].n.min()),
        "hvg_n_max": int(hv[hv.analysis_set == cs].n.max()),
        "sx": {f"{a}_{d}": unchanged(a, d, cs) for a in ("mu_all", "top20_genes", "cluster_bootstrap") for d in (p, r)},
        "sens_full": x.loc[("full_set", p, "all", "C3")].to_dict(),
        "ladder_top": {m: lad.set_index("model").at[m, "highest_rung"] for m in lad.model},
        "ladder_row": lad.set_index("model").to_dict("index"),
        "repl_cluster": "".join(x.loc[("cluster_bootstrap", r, cs)].verdict),
        "repl_mu_all": "".join(x.loc[("mu_all", r, cs)].verdict),
        "repl_mse": mt[(mt.dataset == r) & (mt.analysis_set == cs) & (mt.fold == "pooled") & (mt.metric == "mse")].set_index("model")["mean"].to_dict(),
        "hvg_ok": all(unchanged("hvg_train", p, st) for st in (cs, "all")),
        "hvg_c3": x.loc[("hvg_all", p, "all", "C3")].to_dict(),
        "chart": figures.html_headline(mt, diag[p][cs]["mean_ceil_pspec"], p, cs),
        "chart_all": figures.html_headline(mt, diag[p]["all"]["mean_ceil_pspec"], p, "all"),
        "css": (root / "reports/project_page.css").read_text(),
        "primary": p, "replication": r,
        "t": {
            "models": tables.models(mt, p, cs, HEADLINE), "models_repl": tables.models(mt, r, cs, HEADLINE),
            "models_all": tables.models(mt, p, "all", HEADLINE),
            "full1": tables.models(mt, p, cs, cfg("eval")["metrics"][:5]),
            "full2": tables.models(mt, p, cs, cfg("eval")["metrics"][5:]),
            "full1_repl": tables.models(mt, r, cs, cfg("eval")["metrics"][:5]),
            "full2_repl": tables.models(mt, r, cs, cfg("eval")["metrics"][5:]),
            "doubles1": tables.models(mt, r, "doubles", cfg("eval")["metrics"][:5]),
            "doubles2": tables.models(mt, r, "doubles", cfg("eval")["metrics"][5:]),
            "cmp": tables.comparisons(comps, p, cs), "cmp_repl": tables.comparisons(comps, r, cs),
            "cmp_all": tables.comparisons(comps, p, "all"),
            "cmp_out": tables.comparisons(comps, p, "out_of_panel"),
            "cmp_doubles": tables.comparisons(comps, r, "doubles"),
            "ladder": tables.ladder(lad, rungs), "rungs": tables.rung_key(rungs),
            "sens": tables.sensitivity(sens, LABELS), "strata": tables.go_strata(csv("go_strata"), p),
            "longcap": tables.longcap(long, p, cs), "longcap_all": tables.longcap(long, p, "all"),
        },
    }  # fmt: skip
    return ctx


def check_claims(k: dict) -> None:
    """Every qualitative statement the templates make. If one stops being true, rewrite the prose."""
    c, a, r, o, alpha = k["c"], k["ca"], k["cr"], k["co"], k["study"]["alpha"]
    up = lambda x: x["obs"] > 0 and x["p_holm"] < alpha  # noqa: E731
    down = lambda x: x["obs"] < 0 and x["p_holm"] < alpha  # noqa: E731
    f, s, m = k["d"]["frac_of_noise_ceiling_pspec"], k["sx"], k["d"]["mean"]
    claims = {
        "M2 is the best learned model on both datasets": k["best"]["selected"] == "M2" and r["C1"]["a"] == "M2",
        "primary verdicts": [k["w"][h] for h in ("H1", "H2", "H3", "H4a", "H4b")]
        == ["not supported", "supported", "stands", "supported", "supported"],
        "C1, C2, C4-C6 significant, C3 null": all(up(c[i]) for i in ("C1", "C2", "C4", "C5", "C6")) and not up(c["C3"]) and not down(c["C3"]),
        "GO baselines are at least level with M2 on pspec_r": min(m["B2-GO"]["pspec_r"], m["B3"]["pspec_r"]) >= m["M2"]["pspec_r"],
        "B3 has the highest raw_r": max(m, key=lambda x: m[x]["raw_r"]) == "B3",
        "full set: every registered comparison positive": all(up(a[f"C{i}"]) for i in range(1, 7)),
        "full set: C4, C5 and C6 larger than on common support": all(a[i]["obs"] > c[i]["obs"] for i in ("C4", "C5", "C6")),
        "full set: B2 no better than B0 on pspec_r": k["da"]["mean"]["B2"]["pspec_r"] <= k["da"]["mean"]["B0"]["pspec_r"],
        "full set: B3 best and M2 third on pspec_r": sorted(k["da"]["mean"], key=lambda x: -k["da"]["mean"][x]["pspec_r"])[:3] == ["B3", "B2-GO", "M2"],
        "out of panel: C4 and C5 positive": up(o["C4"]) and up(o["C5"]),
        "replication: C2, C4-C6 positive, C1 and C3 negative": all(up(r[i]) for i in ("C2", "C4", "C5", "C6")) and down(r["C1"]) and down(r["C3"]),
        "replication H1 passes with a negative d": k["wr"]["H1"] == "supported" and r["C1"]["obs"] < 0,
        "primary robust": s[f"mu_all_{k['primary']}"] and s[f"top20_genes_{k['primary']}"] and s[f"cluster_bootstrap_{k['primary']}"],
        "replication fragile": not (s[f"mu_all_{k['replication']}"] or s[f"top20_genes_{k['replication']}"] or s[f"cluster_bootstrap_{k['replication']}"]),
        "replication: B0's pspec_r exceeds M2's": k["dr"]["mean"]["B0"]["pspec_r"] > k["dr"]["mean"]["M2"]["pspec_r"],
        "hvg: test cells do not matter, the smaller panel reverses C3": k["hvg_ok"] and (k["hvg_c3"]["ref_verdict"], k["hvg_c3"]["verdict"]) == ("+", "-"),
        "replication verdicts under the cluster bootstrap and mu_all": k["repl_cluster"] == "000000" and [k["repl_mu_all"][i] for i in (1, 3, 4, 5)] == ["0"] * 4,
        "replication: M2 mse worse than B0": k["repl_mse"]["M2"] > k["repl_mse"]["B0"],
        "shuffled graph scores below no graph": m["M3"]["pspec_r"] < m["M1"]["pspec_r"],
        "ladder": k["ladder_top"]["M2"] == "L6" and k["ladder_top"]["B3"] == k["ladder_top"]["B2-GO"] == "L5" and k["ladder_top"]["B2"] == "L4",
        "M2 does not replicate on the ladder": not k["ladder_row"]["M2"]["L7"],
        "GO models pass three quarters of the ceiling": min(f["M2"], f["B3"], f["B2-GO"]) > 0.75,
        "M2 mostly stopped by the cap": k["cap"]["n"] > k["cap"]["of"] / 2,
        "higher cap: no run reaches it": all(t["n_at_cap"] == 0 for d in k["lc"]["datasets"].values() for t in d["training"].values()),
        "higher cap: models that never met the old cap are unchanged": max(
            v for d in k["lc"]["datasets"].values() for mod, v in d["max_abs_change_pspec_r"].items() if mod != "M2"
        ) < 1e-5,
        "higher cap: M2 gains almost nothing": abs(k["e"]["E1"]["obs"]) < 0.01 and k["e"]["E1"]["verdict"] == "0",
        "higher cap: common support, M2 level with B3 and B2-GO on pspec_r": k["e"]["E2"]["verdict"] == k["e"]["E3"]["verdict"] == "0" and k["e"]["E2"]["obs"] < 0 and k["e"]["E3"]["obs"] < 0,
        "higher cap: all knockdowns, M2 below B3 and B2-GO on pspec_r": k["ea"]["E2"]["verdict"] == k["ea"]["E3"]["verdict"] == "-",
        "higher cap: raw_r, M2 below B3 and above B2-GO": (k["e"]["E9"]["verdict"], k["e"]["E10"]["verdict"]) == ("-", "+"),
        "higher cap: C4 and C5 directions hold": k["e"]["E6"]["verdict"] == k["e"]["E7"]["verdict"] == "+",
        "higher cap: replication unchanged": abs(k["er"]["E1"]["obs"]) < 1e-5,
        "additive beats the mean on doubles": up(k["dbl"]["D1"]) and up(k["dbl"]["D4"]),
    }  # fmt: skip
    if bad := [n for n, ok in claims.items() if not ok]:
        raise ValueError(f"write-up prose no longer matches the results: {bad}")


def render_all(root: Path) -> dict[str, str]:
    ctx = context(root)
    check_claims(ctx)

    def fill(n: str, ext: str = "md") -> str:
        return (root / f"reports/{n}_template.{ext}").read_text().format(**ctx)

    readme = (root / "README.md").read_text()
    i, j = readme.index(MARKS[0]) + len(MARKS[0]), readme.index(MARKS[1])
    return {"writeup": fill("writeup"), "site_post": fill("site_post"),
            "project_page": fill("project_page", "html"), "project_details": fill("project_details"),
            "readme": readme[:i] + "\n" + fill("readme_results") + readme[j:]}  # fmt: skip
