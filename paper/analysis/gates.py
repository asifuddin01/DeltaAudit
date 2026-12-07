"""Gates G9, G2, G10, G3 with G8, G4, the inputs of G7, and r0 of RQ1 (section 3.11), run in this order
between step 1 of the registration and the addendum. nadig.py runs first for HepG2 and Jurkat.

What each reads, and what leaves it:
- G9: a screen's table: the authors' obs for RPE1 and the genome-wide K562 screen, the table of
  nadig.py for HepG2 and Jurkat. Writes the gene list and its SHA-256.
- G2: the gene list and two GO releases: coverage of the screen's genes by the release before it, and
  the screen's public date against its data release (`dates.json`).
- G10: the gene list and the graphs: gene pairs at the neighbour threshold in the restricted graph
  against the mean of 20 matched removals, for the registered RQ2 test and for RQ3, and the size of
  both restrictions (G3 needs them).
- G3: the discovery screen on the z-normalized scale (Amendment 9): the standard error of the
  registered RQ2 contrast, 20 block placebos of it and of RQ3, the power of the t interval of section
  3.8, and PC8 at the confirmatory sizes. Standard errors, the placebos' spread and mean, and planted
  contrasts leave it; the real contrast does not.
- G4: the confirmatory responses: the standard error of theta_1 per screen and pooled, and the
  detectable distance d. Nothing else leaves it.
- G7: cells and reliability per screen, without any prediction.
- r0: a PC1-type world (responses that follow the prior exactly) on each screen's genes, similarity
  and clusters, with the folds of the confirmatory RQ1.
Each writes paper/analysis/gates/<gate>[_<screen>].json and prints only what it writes.
Run on the Mac from the repo root:
  PYTHONPATH=src:paper/analysis caffeinate -i .venv/bin/python paper/analysis/gates.py G9 rpe1
Tests of the pure functions: tests/test_gates.py.
"""

import functools
import hashlib
import json
import sys
import time
from pathlib import Path
from statistics import NormalDist

import archive as ar
import numpy as np
import pandas as pd
import provenance as pv
import screens as sc
from graph_premise import ASPECTS, CUT, GAF, MIN_J, PHENOTYPE, TOP_K

SCREENS = ("rpe1", "k562_gw", "hepg2", "jurkat")
GROUP = {"rpe1": "replogle", "k562_gw": "replogle", "hepg2": "nadig", "jurkat": "nadig"}
BULK = {
    "rpe1": Path("data/raw/replogle_rpe1/rpe1_normalized_bulk_01/rpe1_normalized_bulk_01.h5ad"),
    "k562_gw": Path("data/raw/replogle_k562_gwps/K562_gwps_normalized_bulk_01/K562_gwps_normalized_bulk_01.h5ad"),
}  # fmt: skip
DISCOVERY_BULK = Path("data/raw/replogle_k562_essential_bulk/K562_essential_normalized_bulk_01/K562_essential_normalized_bulk_01.h5ad")  # fmt: skip
BASE = Path("data/raw/go_archive/goa_human_2026-05-19/goa_human.gaf.gz")
OBO = Path("data/raw/go_archive/go_basic_obo_2026-05-19/go-basic.obo")
PRE = {"replogle": Path("data/raw/go_archive/goa_human_2021-12-15/goa_human.gaf.gz"),
       "nadig": Path("data/raw/go_archive/goa_human_2024-06-17/goa_human.gaf.gz")}  # fmt: skip
OUT = Path("paper/analysis/gates")
SEED, N_FOLDS, N_NULL, B = 20261203, 5, 10, 10_000
REPEATS, REPEATS_RQ1, N_MATCHED, N_PLACEBOS = 5, 20, 20, 20
PLACEBO_DRAWS, PLACEBO_NULL = (
    10,
    3,
)  # one fold repeat, three null draws, ten matched removals
TOL, COVER, POWER, MAX_D, MAX_INSIDE = 0.05, 0.9, 0.9, 0.15, 0.10
DELTA, R0_REPS = 0.05, 20


# --- pure functions (tests/test_gates.py) ---------------------------------------------------
def gene_list(t: pd.DataFrame, deg: str = "anderson_darling_counts", min_deg: int = sc.MIN_DEG,
              essential: set[str] | None = None) -> pd.DataFrame:  # fmt: skip
    """The rule of section 3.2: strong perturbations, one per gene (the one with the most cells),
    then at least 30 cells; scored unless the gene is in the essential library (genome-wide screen).
    """
    labels = t["label"].astype(str).to_numpy()
    genes = np.array([sc.parse_label(x)[0] for x in labels])
    ok = sc.strong(t, deg, min_deg) & ~np.array([sc.is_control(x) for x in labels])
    cells = t["num_cells_filtered"].to_numpy(float)
    nodes = sorted(set(genes[ok]))
    rows = sc.rows_for_nodes(genes, ok, cells, nodes)
    out = pd.DataFrame(
        {"gene": nodes, "label": labels[rows], "cells": cells[rows].astype(int)}
    )
    out = out[out["cells"] >= sc.MIN_CELLS].reset_index(drop=True)
    out["scored"] = True if essential is None else ~out["gene"].isin(essential)
    return out


def pairs_above(sets: pv.Sets, tau: float = MIN_J) -> int:
    """Gene pairs whose Jaccard similarity reaches the neighbour threshold."""
    return int((np.triu(pv.similarity(sets), 1) >= tau).sum())


def balance(restricted: int, controls, tol: float = TOL) -> dict:
    mean = float(np.mean(controls))
    gap = abs(mean - restricted) / restricted
    return {"restricted": restricted, "control_mean": round(mean, 1), "relative_gap": round(gap, 4), "within": gap <= tol}  # fmt: skip


def discovery_size(pairs: int, n_genes: int, n_discovery: int) -> int:
    """A restriction's pairs per gene, expressed for the discovery screen (Amendment 8, item 4)."""
    return int(round(pairs / n_genes * n_discovery))


def g4_distance(se: float, b: float) -> float:
    z = NormalDist().inv_cdf
    return (z(0.975) + z(0.80)) * se / b


def planted_blocks(base: pv.Sets, planted: pv.Sets) -> dict:
    """Planted pairs as a paper would add them (Amendment 10): a new term with its genes is one block,
    the terms copied to one gene are one block."""
    out: dict = {}
    for i, (b, p) in enumerate(zip(base, planted, strict=True)):
        for t in sorted(p - b):
            out.setdefault(t if t.startswith("PLANT:") else f"COPY:{i}", []).append(
                (i, t)
            )
    return out


def pc8_verdict(smallest: dict, largest: dict) -> str:
    """Amendment 8, item 4: (a) failing at the largest size fails; (a) and (b) holding at the smallest
    size hold; otherwise every size is run."""
    if not largest["beyond"]:
        return "fails"
    if smallest["beyond"] and smallest["inside_share"] <= MAX_INSIDE:
        return "holds"
    return "every size"


# --- files ------------------------------------------------------------------------------
def write(name: str, out: dict) -> None:
    OUT.mkdir(parents=True, exist_ok=True)
    (OUT / f"{name}.json").write_text(json.dumps(out, indent=1, default=str) + "\n")
    print(json.dumps(out, indent=1, default=str), flush=True)


def obs_table(path: Path) -> pd.DataFrame:
    """The authors' per-perturbation table (obs only; the expression matrix is not read)."""
    import anndata as ad

    obs = ad.read_h5ad(path, backed="r").obs.copy()
    obs.insert(0, "label", obs.index.astype(str))
    return obs.reset_index(drop=True)


def essential_library() -> set[str]:
    labels = obs_table(DISCOVERY_BULK)["label"]
    return {sc.parse_label(x)[0] for x in labels if not sc.is_control(x)}


def load_list(screen: str) -> pd.DataFrame:
    return pd.read_csv(OUT / f"G9_{screen}.tsv", sep="\t")


@functools.lru_cache(maxsize=1)
def _obo() -> dict:
    return ar.read_obo_map(OBO.read_text().splitlines())


@functools.lru_cache(maxsize=1)
def _base():
    return ar.read_annotations(BASE, ASPECTS)


@functools.lru_cache(maxsize=2)
def _pre(group: str):
    rows, _ = ar.read_annotations(PRE[group], ASPECTS)
    return ar.pair_set(rows, _obo()), frozenset(a for a, *_ in rows)


@functools.lru_cache(maxsize=1)
def _registered():
    return pv.read_rows(GAF, ASPECTS)


def graphs(nodes: list[str], group: str) -> dict:
    """The graphs of the registered RQ2 test (base and early pairs, rows keyed by reference with late
    flags, and its blocks, Amendment 10) and of RQ3 (the registered release and its restriction).
    """
    term_map, (rows, syn) = _obo(), _base()
    acc = ar.accessions(nodes, rows, syn)
    raw = pv.by_node(
        nodes, [(s, t, c, k) for _, s, t, c, _, k in rows], syn
    )  # rows: (code, reference key)
    base_ann = []
    for d in raw:
        m: dict = {}
        for t, rs in d.items():
            m.setdefault(term_map.get(t, t), []).extend(rs)
        base_ann.append(m)
    base = [set(d) for d in base_ann]
    early = ar.early_sets(base, acc, _pre(group)[0])
    flagged = [{t: [(c, k, t not in e) for c, k in rs] for t, rs in d.items()} for d, e in zip(base_ann, early, strict=True)]  # fmt: skip
    real, cand = pv.blocks_by_reference(flagged, lambda r: r[2])
    reg_rows, reg_syn = _registered()
    ann = pv.by_node(nodes, reg_rows, reg_syn)
    full = pv.sets_where(ann, lambda r: True)
    return {"acc": acc, "base": base, "early": early, "flagged": flagged, "real": real, "cand": cand,
            "ann": ann, "full": full, "no_pheno": pv.sets_where(ann, lambda r: r[0] not in PHENOTYPE)}  # fmt: skip


def null_perms(full: pv.Sets, n: int, seed) -> list[np.ndarray]:
    """Ten relabellings within quintiles of the unrestricted graph's annotation counts (section 3.4)."""
    counts = np.array([len(s) for s in full])
    strata = np.searchsorted(np.quantile(counts, [0.2, 0.4, 0.6, 0.8]), counts)
    return [
        pv.permute_within(strata, np.random.default_rng([*seed, i])) for i in range(n)
    ]


def minus(sets: pv.Sets, pairs) -> pv.Sets:
    out = [set(x) for x in sets]
    for i, t in pairs:
        out[i].discard(t)
    return out


def rq2_control(gr: dict, rng) -> pv.Sets:
    """The block-matched control of the registered RQ2 test (Amendment 10): the base graph without
    early blocks that copy the late blocks in amount and shape; it keeps the late pairs.
    """
    return minus(gr["base"], pv.block_matched(gr["real"], gr["cand"], gr["base"], rng))


def placebos_rq2(w, gr: dict, n: int, offset: int) -> np.ndarray:
    """Registered RQ2 (Amendment 10): each placebo removes early blocks that copy the late blocks
    (block-matched), and is compared with its own block-matched removal from the other early blocks.
    """
    out = []
    for rep in range(n):
        rng = np.random.default_rng([SEED, offset + rep])
        fold = pv.random_folds(
            np.bincount(pv.cluster_folds(w["labels"], N_FOLDS, rng)), rng
        )
        perms = null_perms(w["full"], PLACEBO_NULL, (SEED, offset + 500 + rep))
        keys: list = []
        pairs = pv.block_matched(gr["real"], gr["cand"], gr["base"], rng, keys_out=keys)
        fake = {k: gr["cand"][k] for k in keys}
        rest = {k: v for k, v in gr["cand"].items() if k not in fake}
        placebo = minus(gr["base"], pairs)
        draws = [_benefit(w, minus(gr["base"], pv.block_matched(fake, rest, gr["base"], rng)), fold, perms) for _ in range(PLACEBO_DRAWS)]  # fmt: skip
        out.append(
            float((_benefit(w, placebo, fold, perms) - np.mean(draws, axis=0)).mean())
        )
        print(f"placebo RQ2 {rep} {out[-1]:+.5f}", flush=True)
    return np.array(out)


def restriction_balance(gr: dict) -> dict:
    """G10 for one gene list: per restriction, its size and the balance of its control (the
    block-matched control of Amendment 10 for the registered RQ2 test, the matched removal for RQ3).
    """

    def lost(a, b):
        return int(sum(len(x) - len(y) for x, y in zip(a, b, strict=True)))

    out = {}
    for q, (full, kept) in {
        "RQ2": (gr["base"], gr["early"]),
        "RQ3": (gr["full"], gr["no_pheno"]),
    }.items():
        matched = [pv.remove_matched(full, kept, np.random.default_rng([SEED, 900 + i])) for i in range(N_MATCHED)]  # fmt: skip
        row = {"pairs_removed": lost(full, kept), "genes_losing_a_term": int(sum(len(a) > len(b) for a, b in zip(full, kept, strict=True)))}  # fmt: skip
        if q == "RQ2":
            block = [
                rq2_control(gr, np.random.default_rng([SEED, 950 + i]))
                for i in range(N_MATCHED)
            ]
            nb = balance(pairs_above(kept), [pairs_above(c) for c in block])
            amount = balance(row["pairs_removed"], [lost(full, c) for c in block])
            row |= {"neighbours": nb, "amount": amount, "within": nb["within"] and amount["within"],
                    "matched_removal_sensitivity": balance(pairs_above(kept), [pairs_above(c) for c in matched])}  # fmt: skip
        else:
            row |= balance(pairs_above(kept), [pairs_above(c) for c in matched])
        out[q] = row
    return out


def public_date(preprint: str, data_release: str | None) -> str:
    """Section 3.3: a screen's public date is the earlier of its preprint and its data release."""
    return min(d for d in (preprint, data_release) if d)


def date_check(public: str, pre_release: str, releases: list[str]) -> dict:
    """G2: the registered pre-screen release must be the last GO release before the public date."""
    before = [r for r in sorted(releases) if r < public]
    after = [r for r in sorted(releases) if r >= public]
    last = before[-1] if before else None
    return {"public_date": public, "last_release_before": last, "next_release": after[0] if after else None,
            "matches": last == pre_release}  # fmt: skip


# --- the gates --------------------------------------------------------------------------
def g9(screen: str) -> None:
    if screen in BULK:
        t, deg, min_deg, source = obs_table(BULK[screen]), "anderson_darling_counts", sc.MIN_DEG, "the authors' table (obs only)"  # fmt: skip
    else:
        t, deg, min_deg, source = pd.read_csv(OUT / f"nadig_{screen}_table.csv"), "z_deg_counts", sc.PROXY_DEG, "nadig.py"  # fmt: skip
    g = gene_list(t, deg, min_deg, essential_library() if screen == "k562_gw" else None)
    OUT.mkdir(parents=True, exist_ok=True)
    g.to_csv(OUT / f"G9_{screen}.tsv", sep="\t", index=False)
    write(f"G9_{screen}", {
        "screen": screen, "source": source, "count_of_changed_genes": deg, "more_than": min_deg,
        "rows": len(t), "strong_rows": int(sc.strong(t, deg, min_deg).sum()), "genes": len(g),
        "scored": int(g["scored"].sum()), "median_cells": float(g["cells"].median()),
        "list_sha256": hashlib.sha256((OUT / f"G9_{screen}.tsv").read_bytes()).hexdigest(),
    })  # fmt: skip


def g2(screen: str) -> None:
    nodes, group = load_list(screen)["gene"].tolist(), GROUP[screen]
    rows, syn = _base()
    share = float(
        ar.covered(ar.accessions(nodes, rows, syn), set(_pre(group)[1])).mean()
    )
    dates = json.loads(Path("paper/analysis/dates.json").read_text())["screens"][group]
    release = (dates.get("data_release") or {}).get("date")
    check = date_check(public_date(dates["first_public"], release), PRE[group].parent.name.split("_")[-1],
                       dates["go_releases_near"]["dates"])  # fmt: skip
    write(f"G2_{screen}", {"screen": screen, "pre_screen_release": PRE[group].parent.name,
                           "coverage": round(share, 4), "coverage_passes": share >= COVER,
                           "preprint": dates["first_public"], "data_release": release, "dates": check,
                           "passes": share >= COVER and check["matches"]})  # fmt: skip


def g10(screen: str) -> None:
    lst = load_list(screen)
    gr = graphs(lst["gene"].tolist(), GROUP[screen])
    write(
        f"G10_{screen}",
        {
            "screen": screen,
            "genes": len(lst),
            "per_restriction": restriction_balance(gr),
        },
    )


def discovery_z() -> dict:
    """The discovery screen with its z-normalized responses (Amendment 9)."""
    import scale_check as scc
    from pilot import DS, load

    from deltaaudit.eval.metrics import target_mask

    w = load(DS)
    y, symbols, _ = scc.z_responses(w["nodes"])
    w["y"], w["keep"] = y, ~target_mask([[n] for n in w["nodes"]], symbols)
    level = json.loads(Path("paper/analysis/scale_check.json").read_text())["z"][
        "benefit"
    ]
    w["margin"] = DELTA * level
    return w


def _benefit(w, sets, fold, perms):
    return pv.benefit(pv.similarity(sets), w["y"], w["keep"], fold, perms, TOP_K, MIN_J)


def placebos(w, ann, restricted, full, n: int, offset: int) -> np.ndarray:
    """RQ3: mean contrasts of n block placebos by paper, each against its own matched removals
    (PC5's settings: one fold repeat, three null draws, ten matched removals)."""
    import positive_controls as pc

    real, cand = pc.blocks(ann, restricted)
    out = []
    for rep in range(n):
        rng = np.random.default_rng([SEED, offset + rep])
        fold = pv.random_folds(
            np.bincount(pv.cluster_folds(w["labels"], N_FOLDS, rng)), rng
        )
        perms = null_perms(w["full"], PLACEBO_NULL, (SEED, offset + 500 + rep))
        placebo = minus(full, pc.block_placebo(real, cand, full, rng))
        draws = [_benefit(w, pv.remove_matched(full, placebo, rng), fold, perms) for _ in range(PLACEBO_DRAWS)]  # fmt: skip
        out.append(
            float((_benefit(w, placebo, fold, perms) - np.mean(draws, axis=0)).mean())
        )
        print(f"placebo {offset} {rep} {out[-1]:+.5f}", flush=True)
    return np.array(out)


def pc8_at(w, base, pairs: int, sd: float, bias: float, key: tuple, control) -> dict:
    """PC8 (Amendment 8) at one size on the z scale: per configuration, planted contrasts and the
    decisions of the t interval; 20 replicates, 100 where the first 20 lie beyond the margin.
    `control(planted, rng)` is the control graph of the question (Amendment 10 for RQ2).
    """
    import positive_controls as pc

    similar, margin, n = pc.response_similar(w["y"]), w["margin"], len(w["y"])
    k = len(np.unique(w["labels"]))
    configs = {}
    for kind, ms in pc.KINDS8.items():
        for m in ms:
            rows: list = []
            while len(rows) < pc.pc8_target(rows, 20, 100, margin):
                rep = len(rows)
                rng = np.random.default_rng([SEED, *key, pairs, rep])
                late = (pc.planted(base, similar, pc.matched_fraction(pairs, m, n), m, rng) if kind == "new"
                        else pc.planted_copies(base, similar, pc.copied_genes(pairs, m, n), m, rng))  # fmt: skip
                rng = np.random.default_rng([SEED, *key, pairs, 50_000 + rep])
                fold = pv.random_folds(
                    np.bincount(pv.cluster_folds(w["labels"], N_FOLDS, rng)), rng
                )
                perms = null_perms(
                    w["full"], PLACEBO_NULL, (SEED, *key, pairs, 60_000 + rep)
                )
                draws = [
                    _benefit(w, control(late, rng), fold, perms)
                    for _ in range(PLACEBO_DRAWS)
                ]
                d = _benefit(w, base, fold, perms) - np.mean(draws, axis=0) - bias
                est, boot = float(d.mean()), pv.cluster_means(d, w["labels"], B, rep)
                lo, hi = pv.widened_t_interval(est, boot, sd, N_PLACEBOS, k)
                rows.append((est, pv.decide_interval(lo, hi, margin)))
            est = np.array([r[0] for r in rows])
            configs[f"{kind}:{m}"] = {
                "reps": len(rows), "mean_planted": round(float(est.mean()), 5),
                "share_of_margin": round(float(abs(est.mean()) / margin), 3),
                "beyond": bool(abs(est[:20].mean()) > margin),
                "inside_share": round(float(np.mean([r[1] == "inside" for r in rows])), 3),
            }  # fmt: skip
            print(f"PC8 {pairs} {kind}:{m}", configs[f"{kind}:{m}"], flush=True)
    meets = [c for c in configs.values() if c["beyond"] and c["reps"] >= 100]
    return {"pairs": pairs, "per_config": configs, "beyond": any(c["beyond"] for c in configs.values()),
            "inside_share": min((c["inside_share"] for c in meets), default=1.0)}  # fmt: skip


def g3() -> None:
    t0, w = time.time(), discovery_z()
    gr = graphs(w["nodes"], "replogle")
    k = len(np.unique(w["labels"]))
    perms = null_perms(w["full"], N_NULL, (SEED,))
    diffs = []
    for r in range(
        REPEATS
    ):  # the registered RQ2 contrast with its block-matched control; it stays in memory
        rng = np.random.default_rng([SEED, 100 + r])
        fold = pv.random_folds(
            np.bincount(pv.cluster_folds(w["labels"], N_FOLDS, rng)), rng
        )
        rng = np.random.default_rng([SEED, 200 + r])
        control = [
            _benefit(w, rq2_control(gr, rng), fold, perms) for _ in range(N_MATCHED)
        ]
        diffs.append(_benefit(w, gr["early"], fold, perms) - np.mean(control, axis=0))
    se = float(
        pv.cluster_means(np.mean(diffs, axis=0), w["labels"], B, SEED).std(ddof=1)
    )
    del diffs
    p2 = placebos_rq2(w, gr, N_PLACEBOS, 20_000)
    p3 = placebos(
        w, w["ann"], lambda r: r[0] in PHENOTYPE, w["full"], N_PLACEBOS, 21_000
    )
    out = {"scale": "z (Amendment 9)", "control_rq2": "block-matched (Amendment 10)", "margin": round(w["margin"], 5), "clusters": k,
           "RQ2": {"se_bootstrap": round(se, 5), "placebo_sd": round(float(p2.std(ddof=1)), 5), "placebo_mean": round(float(p2.mean()), 5),
                   "power": round(pv.equivalence_power(se, float(p2.std(ddof=1)), N_PLACEBOS, k, w["margin"]), 3)},
           "RQ3": {"placebo_sd": round(float(p3.std(ddof=1)), 5), "placebo_mean": round(float(p3.mean()), 5)}}  # fmt: skip
    out["RQ2"]["power_at_least_0.9"] = out["RQ2"]["power"] >= POWER
    g10s = {s: json.loads((OUT / f"G10_{s}.json").read_text()) for s in SCREENS}
    sizes = {q: {s: discovery_size(g10s[s]["per_restriction"][q]["pairs_removed"], g10s[s]["genes"], len(w["y"])) for s in SCREENS}
             for q in ("RQ2", "RQ3")}  # fmt: skip
    base = {
        "RQ2": gr["early"],
        "RQ3": pv.sets_where(w["ann"], lambda r: r[0] not in PHENOTYPE),
    }
    controls = {
        "RQ2": lambda late, rng: minus(late, pv.block_matched(planted_blocks(gr["early"], late), gr["cand"], late, rng)),
        "RQ3": lambda late, rng: pv.remove_matched(late, base["RQ3"], rng),
    }  # fmt: skip
    for q, p in (("RQ2", p2), ("RQ3", p3)):
        sd, bias, by = float(p.std(ddof=1)), float(p.mean()), {}
        lo, hi = min(sizes[q].values()), max(sizes[q].values())
        for size in sorted({lo, hi}):
            by[size] = pc8_at(w, base[q], size, sd, bias, (30, int(q[-1])), controls[q])
        verdict = pc8_verdict(by[lo], by[hi])
        if verdict == "every size":
            for size in sorted(set(sizes[q].values()) - set(by)):
                by[size] = pc8_at(
                    w, base[q], size, sd, bias, (30, int(q[-1])), controls[q]
                )
            per = [by[sizes[q][s]] for s in SCREENS]
            pooled = {c: {"mean_planted": float(np.mean([x["per_config"][c]["mean_planted"] for x in per])),
                          "inside_share": float(np.mean([x["per_config"][c]["inside_share"] for x in per]))}
                      for c in per[0]["per_config"]}  # fmt: skip
            verdict = "holds" if any(abs(v["mean_planted"]) > w["margin"] and v["inside_share"] <= MAX_INSIDE for v in pooled.values()) else "fails"  # fmt: skip
            out[q]["pc8_pooled"] = pooled
        out[q] |= {"sizes": sizes[q], "pc8": by, "g8": verdict}
    out["RQ2"]["in_family"] = (
        out["RQ2"]["power_at_least_0.9"] and out["RQ2"]["g8"] == "holds"
    )
    out["RQ3"]["in_family"] = out["RQ3"]["g8"] == "holds"
    out["seconds"] = round(time.time() - t0)
    write("G3", out)


def responses(screen: str, lst: pd.DataFrame) -> tuple[np.ndarray, np.ndarray, int]:
    """The screen's responses for its gene list, over its finite measured genes, and the mask that
    leaves out each gene's target. Outcomes: only gate functions that write standard errors call it.
    """
    from deltaaudit.eval.metrics import target_mask

    if screen in BULK:
        import anndata as ad

        a = ad.read_h5ad(BULK[screen], backed="r")
        pos = pd.Series(np.arange(a.n_obs), index=a.obs.index.astype(str))[
            lst["label"]
        ].to_numpy()
        order = np.argsort(pos)
        y = np.empty((len(pos), a.n_vars))
        y[order] = np.asarray(a.X[np.sort(pos)], float)
        genes = a.var["gene_name"].astype(str).to_numpy()
    else:
        z = np.load(
            Path("data/processed") / f"nadig_{screen}" / "pseudobulk.npz",
            allow_pickle=True,
        )
        pos = pd.Series(np.arange(len(z["labels"])), index=z["labels"].astype(str))[
            lst["label"]
        ].to_numpy()
        y, genes = z["mean_z"][pos].astype(float), z["genes"].astype(str)
    cols = sc.finite_columns(y)
    return (
        y[:, cols],
        ~target_mask([[n] for n in lst["gene"]], genes[cols]),
        int((~cols).sum()),
    )


def union_clusters() -> dict[str, np.ndarray]:
    from deltaaudit.eval.stats import go_clusters

    lists = {s: load_list(s)["gene"].tolist() for s in SCREENS}
    union = sorted(set().union(*lists.values()))
    rows, syn = _registered()
    labels = dict(zip(union, go_clusters(pv.sets_where(pv.by_node(union, rows, syn), lambda r: True), CUT), strict=True))  # fmt: skip
    return {s: np.array([labels[g] for g in lists[s]]) for s in SCREENS}


def g4() -> None:
    t0, labels = time.time(), union_clusters()
    level = json.loads(Path("paper/analysis/scale_check.json").read_text())["z"][
        "benefit"
    ]
    rows, syn = _registered()
    theta, lab, out = [], [], {"B_z": level, "repeats": REPEATS_RQ1, "per_screen": {}}
    for si, s in enumerate(SCREENS):
        lst = load_list(s)
        y, keep, dropped = responses(s, lst)
        full = pv.sets_where(
            pv.by_node(lst["gene"].tolist(), rows, syn), lambda r: True
        )
        sim, perms = pv.similarity(full), null_perms(full, N_NULL, (SEED, 40 + si))
        cd_b, rnd_b = [], []
        for r in range(REPEATS_RQ1):
            rng = np.random.default_rng([SEED, 40 + si, 300 + r])
            cd = pv.shuffled_cluster_folds(labels[s], N_FOLDS, rng)
            rnd = pv.random_folds(np.bincount(cd), rng)
            cd_b.append(pv.benefit(sim, y, keep, cd, perms, TOP_K, MIN_J))
            rnd_b.append(pv.benefit(sim, y, keep, rnd, perms, TOP_K, MIN_J))
        d = np.mean(cd_b, axis=0) - 0.5 * np.mean(rnd_b, axis=0)  # stays in memory
        sc_mask = lst["scored"].to_numpy(bool)
        theta.append(d[sc_mask])
        lab.append(labels[s][sc_mask])
        out["per_screen"][s] = {"genes": len(lst), "scored": int(sc_mask.sum()), "measured_genes_dropped": dropped,
                                "se": round(float(pv.cluster_means(d[sc_mask], labels[s][sc_mask], B, SEED).std(ddof=1)), 5)}  # fmt: skip
        print(s, out["per_screen"][s], f"{time.time() - t0:.0f} s", flush=True)
    se = float(pv.pooled_cluster_means(theta, lab, B, SEED).std(ddof=1))
    dist = g4_distance(se, level)
    out |= {"se_pooled": round(se, 5), "d": round(dist, 4), "passes": dist <= MAX_D, "seconds": round(time.time() - t0)}  # fmt: skip
    write("G4", out)


def g7() -> None:
    out = {}
    for s in SCREENS:
        lst = load_list(s)
        y, keep, _ = responses(s, lst)
        cells = lst["cells"].to_numpy(float)
        rel = sc.pseudobulk_reliability(y, cells, keep)
        row = {"median_cells": float(np.median(cells)), "reliability_from_pseudobulk": [round(float(q), 3) for q in np.quantile(rel, [0.25, 0.5, 0.75])]}  # fmt: skip
        if s not in BULK:
            z = np.load(
                Path("data/processed") / f"nadig_{s}" / "pseudobulk.npz",
                allow_pickle=True,
            )
            pos = pd.Series(np.arange(len(z["labels"])), index=z["labels"].astype(str))[
                lst["label"]
            ].to_numpy()
            cols = sc.finite_columns(z["mean_z"][pos])
            from deltaaudit.eval.metrics import target_mask

            kp = ~target_mask([[n] for n in lst["gene"]], z["genes"].astype(str)[cols])
            half = sc.split_half(z["half_a"][pos][:, cols].astype(float), z["half_b"][pos][:, cols].astype(float), kp)  # fmt: skip
            row["split_half"] = [
                round(float(q), 3) for q in np.quantile(half, [0.25, 0.5, 0.75])
            ]
        out[s] = row
    write("G7", out)


def r0(screen: str) -> None:
    """A PC1-type world (mixture 0: covariance = GO similarity) on the screen's genes, similarity and
    union clusters, noise set as PC1 sets it; the folds of the confirmatory RQ1 (shuffled cluster-
    disjoint against random of the same sizes), five repeats, PC1's five null draws."""
    import positive_controls as pc

    lst, labels = load_list(screen), union_clusters()[screen]
    rows, syn = _registered()
    full = pv.sets_where(pv.by_node(lst["gene"].tolist(), rows, syn), lambda r: True)
    w = {"labels": labels, "full": full, "y": np.zeros((len(full), 1))}
    s, draw, sigma, keep = pc.synthetic(w, 0.0)
    shares = []
    for rep in range(R0_REPS):
        perms = null_perms(full, pc.N_NULL, (SEED, 70, rep))
        y = draw(np.random.default_rng([SEED, 71, rep]), sigma)
        cdb, rnb = [], []
        for r in range(REPEATS):
            rng = np.random.default_rng([SEED, 72, rep, r])
            cd = pv.shuffled_cluster_folds(labels, N_FOLDS, rng)
            cdb.append(pv.benefit(s, y, keep, cd, perms, TOP_K, MIN_J).mean())
            rnb.append(pv.benefit(s, y, keep, pv.random_folds(np.bincount(cd), rng), perms, TOP_K, MIN_J).mean())  # fmt: skip
        shares.append(np.mean(cdb) / np.mean(rnb))
    write(f"r0_{screen}", {"screen": screen, "genes": len(full), "reps": R0_REPS, "noise_sigma": round(sigma, 3),
                           "r0": round(float(np.mean(shares)), 3), "sd": round(float(np.std(shares, ddof=1)), 3)})  # fmt: skip


if __name__ == "__main__":
    gate, *args = sys.argv[1:]
    {"G9": g9, "G2": g2, "G10": g10, "G3": g3, "G4": g4, "G7": g7, "r0": r0}[gate](
        *args
    )
