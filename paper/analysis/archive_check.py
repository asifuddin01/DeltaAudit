"""The registered RQ2 graphs on the discovery screen: graph and gene list only, no response.

Base graph (last old-layout release, 2026-05-19) of the discovery screen's genes, its pairs labelled
early or late by the last release before the Replogle screens (2021-12-15), the coverage of gate G2,
and the restriction's size, which PC8 at gate G3 needs. A check that the archive code runs on the real
files; nothing here is an outcome. Run in the device VM from the repo root:
  PYTHONPATH=src:paper/analysis python3 paper/analysis/archive_check.py
Writes paper/analysis/archive_check.json.
"""

import json
from pathlib import Path

import archive as ar
import numpy as np
import pandas as pd
import provenance as pv
from graph_premise import ASPECTS

BASE = Path("data/raw/go_archive/goa_human_2026-05-19/goa_human.gaf.gz")
OBO = Path("data/raw/go_archive/go_basic_obo_2026-05-19/go-basic.obo")
PRE = {"replogle": Path("data/raw/go_archive/goa_human_2021-12-15/goa_human.gaf.gz"),
       "nadig": Path("data/raw/go_archive/goa_human_2024-04-24/goa_human.gaf.gz")}  # fmt: skip
OUT = Path(__file__).with_name("archive_check.json")


def nodes_of(ds: str) -> list[str]:
    meta = pd.read_parquet(Path("data/processed") / ds / "meta.parquet")
    return [t[0] for t in meta.loc[~meta["is_double"], "targets"]]


def main() -> None:
    nodes = nodes_of("replogle_k562")
    term_map = ar.read_obo_map(OBO.read_text().splitlines())
    rows, syn = ar.read_annotations(BASE, ASPECTS)
    acc = ar.accessions(nodes, rows, syn)
    ann = pv.by_node(nodes, [(s, t, c, p) for _, s, t, c, p, _ in rows], syn)
    base = [{term_map.get(t, t) for t in d} for d in ann]
    out = {"genes": len(nodes), "obo_identifiers": len(term_map),
           "genes_without_accession": int(sum(not a for a in acc)),
           "genes_with_terms": int(sum(bool(s) for s in base)),
           "base_pairs": int(sum(len(s) for s in base)), "per_release": {}}  # fmt: skip
    for path in PRE.values():
        old, _ = ar.read_annotations(path, ASPECTS)
        pairs = ar.pair_set(old, term_map)
        early = ar.early_sets(base, acc, pairs)
        late = np.array([len(s) - len(e) for s, e in zip(base, early, strict=True)])
        known = {a for a, *_ in old}
        out["per_release"][path.parent.name] = {
            "coverage": round(float(ar.covered(acc, known).mean()), 4),
            "early_pairs": int(sum(len(e) for e in early)), "late_pairs": int(late.sum()),
            "genes_with_a_late_pair": int((late > 0).sum()),
            "genes_with_no_early_pair": int(sum(bool(s) and not e for s, e in zip(base, early, strict=True))),
            "genes_with_more_late_than_early": int(sum(len(s) - len(e) > len(e) for s, e in zip(base, early, strict=True))),
        }  # fmt: skip
    OUT.write_text(json.dumps(out, indent=1) + "\n")
    print(json.dumps(out, indent=1))


if __name__ == "__main__":
    main()
