"""Dry run of the gate code on the discovery screen: metadata and graphs only, no response.

G9's rule on the discovery screen's own table (the authors' cell counts, against the pilot's 1,070
genes counted by GEARS), and G10's balance and sizes for the discovery genes. Checks that the gate
code runs on the real files and how long it takes; it decides nothing.
Run on the Mac: PYTHONPATH=src:paper/analysis .venv/bin/python paper/analysis/gates_dry_run.py
Writes paper/analysis/gates/dry_run_discovery.json.
"""

import time

import gates as gt
import pandas as pd


def main() -> None:
    t0 = time.time()
    meta = pd.read_parquet("data/processed/replogle_k562/meta.parquet")
    pilot = [t[0] for t in meta.loc[~meta["is_double"], "targets"]]
    g = gt.gene_list(gt.obs_table(gt.DISCOVERY_BULK))
    out = {"g9_rule_on_the_authors_table": len(g), "pilot_genes": len(pilot),
           "both": len(set(g["gene"]) & set(pilot)), "only_rule": len(set(g["gene"]) - set(pilot)),
           "only_pilot": len(set(pilot) - set(g["gene"])), "seconds_g9": round(time.time() - t0)}  # fmt: skip
    t1 = time.time()
    gr = gt.graphs(pilot, "replogle")
    out["seconds_graphs"] = round(time.time() - t1)
    out["g10"] = gt.restriction_balance(gr)
    out["seconds_total"] = round(time.time() - t0)
    gt.write("dry_run_discovery", out)


if __name__ == "__main__":
    main()
