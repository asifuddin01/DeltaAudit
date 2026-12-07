"""The registered test of RQ2 (section 3.7): the base graph of the last old-layout release, its pairs
labelled early or late by the last release before a screen, and that release's coverage of the
screen's genes (gate G2).

Genes are matched across releases by their database accession (from the base release, by symbol or an
unambiguous synonym of the same file, as in the released pipeline), and terms by their current
identifier through the alternative identifiers and single replacements of the base release's ontology.
Pure functions apart from the two readers; no file output. Tests: tests/test_archive.py.
"""

import csv
import gzip
from collections.abc import Iterable
from pathlib import Path

import numpy as np

from deltaaudit.data.go_graph import (
    ASPECT,
    EVIDENCE,
    GO_ID,
    QUALIFIER,
    SYMBOL,
    read_gaf,
)

DB, DB_ID, REFERENCE = 0, 1, 5
Pair = tuple[
    str, str, str, str, int | None
]  # accession, symbol, term, evidence, first PubMed id


def read_obo_map(lines: Iterable[str]) -> dict[str, str]:
    """Identifier -> current identifier: a term's own id and its alternative ids, and an obsolete
    term with exactly one replacement. Obsolete terms without one, or with several, are left out.
    """
    out: dict[str, str] = {}
    stanza: dict[str, list[str]] | None = None

    def close(st):
        if not st or "id" not in st:
            return
        tid = st["id"][0]
        if st.get("is_obsolete", ["false"])[0] == "true":
            if len(st.get("replaced_by", [])) == 1:
                out[tid] = st["replaced_by"][0]
            return
        for x in (tid, *st.get("alt_id", [])):
            out[x] = tid

    for line in lines:
        line = line.strip()
        if line.startswith("["):
            close(stanza)
            stanza = {} if line == "[Term]" else None
        elif stanza is not None and ": " in line:
            key, value = line.split(": ", 1)
            stanza.setdefault(key, []).append(value.split(" ! ")[0].strip())
    close(stanza)
    return out


def reference_key(refs: str) -> str:
    """A row's reference: its smallest PubMed id, else its smallest other reference (a GO_REF
    identifier names the source of electronic and other paperless annotation; Amendment 10).
    """
    parts = [x for x in refs.split("|") if x]
    pm = [int(x[5:]) for x in parts if x[:5] == "PMID:" and x[5:].isdigit()]
    return f"PMID:{min(pm)}" if pm else min(parts, default="")


def read_annotations(
    path: Path, aspects: list[str]
) -> tuple[list[Pair], dict[str, str]]:
    """Every non-NOT row of the aspects, with its accession, and the unambiguous synonyms of the same
    file (read_gaf of the released pipeline)."""
    rows: list[Pair] = []
    with gzip.open(path, "rt", newline="") as f:
        for r in csv.reader(f, delimiter="\t", quoting=csv.QUOTE_NONE):
            if not r or r[0].startswith("!") or "NOT" in r[QUALIFIER].split("|"):
                continue
            if r[ASPECT] not in aspects:
                continue
            ids = [int(x[5:]) for x in r[REFERENCE].split("|") if x[:5] == "PMID:" and x[5:].isdigit()]  # fmt: skip
            rows.append((f"{r[DB]}:{r[DB_ID]}", r[SYMBOL], r[GO_ID], r[EVIDENCE], min(ids) if ids else None, reference_key(r[REFERENCE])))  # fmt: skip
    return rows, read_gaf(path, aspects, [])[1]


def accessions(
    nodes: list[str], rows: list[Pair], synonyms: dict[str, str]
) -> list[set[str]]:
    """The accessions of each node in the release of `rows`: by symbol, else by synonym."""
    table: dict[str, set[str]] = {}
    for acc, symbol, *_ in rows:
        table.setdefault(symbol, set()).add(acc)
    return [set(table.get(n) or table.get(synonyms.get(n, ""), set())) for n in nodes]


def pair_set(rows: list[Pair], term_map: dict[str, str]) -> set[tuple[str, str]]:
    """(accession, current term) of every row of an older release."""
    return {(acc, term_map.get(term, term)) for acc, _, term, *_ in rows}


def early_sets(base: list[set[str]], acc: list[set[str]], pairs: set[tuple[str, str]]):
    """Per gene, the terms of the base graph that the older release already had for one of the gene's
    accessions (early); the others are late."""
    return [{t for t in s if any((a, t) in pairs for a in acc_i)} for s, acc_i in zip(base, acc, strict=True)]  # fmt: skip


def covered(acc: list[set[str]], known: set[str]) -> np.ndarray:
    """Whether the older release annotates the gene at all (gate G2)."""
    return np.array([bool(a & known) for a in acc], dtype=bool)
