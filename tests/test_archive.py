"""The registered test of RQ2: releases matched by accession and current term (paper/analysis/archive.py),
written before the code."""

import gzip
import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "paper/analysis"))
import archive as ar  # noqa: E402

OBO = """format-version: 1.2

[Term]
id: GO:0000001
name: kept
alt_id: GO:0000099

[Term]
id: GO:0000002
name: gone, one replacement
is_obsolete: true
replaced_by: GO:0000001

[Term]
id: GO:0000003
name: gone, two replacements
is_obsolete: true
replaced_by: GO:0000001
replaced_by: GO:0000004

[Term]
id: GO:0000004
name: other

[Term]
id: GO:0000005
name: gone, none
is_obsolete: true

[Typedef]
id: part_of
"""


def gaf(path: Path, rows: list[list[str]]) -> Path:
    with gzip.open(path, "wt") as f:
        f.write("!gaf-version: 2.2\n")
        for r in rows:
            f.write("\t".join(r) + "\n")
    return path


def row(
    acc, sym, term, code="IDA", ref="PMID:5", aspect="P", qual="involved_in", syn=""
):
    return ["UniProtKB", acc, sym, qual, term, ref, code, "", aspect, "", syn, "protein", "taxon:9606", "20210101", "X", "", ""]  # fmt: skip


def test_obo_map_follows_alternative_ids_and_single_replacements():
    m = ar.read_obo_map(OBO.splitlines())
    assert m["GO:0000001"] == "GO:0000001" and m["GO:0000099"] == "GO:0000001"
    assert m["GO:0000002"] == "GO:0000001"
    assert (
        "GO:0000003" not in m and "GO:0000005" not in m
    )  # ambiguous or no replacement
    assert m["GO:0000004"] == "GO:0000004" and "part_of" not in m


def test_read_annotations_keeps_accessions_and_drops_not_rows(tmp_path):
    p = gaf(tmp_path / "a.gaf.gz", [
        row("P1", "AAA", "GO:0000001", syn="OLD1|ALIAS"),
        row("P1", "AAA", "GO:0000004", qual="NOT|involved_in"),
        row("P2", "BBB", "GO:0000004", ref="GO_REF:0000043", code="IEA", aspect="F"),
        row("P3", "CCC", "GO:0000004", aspect="F", syn="ALIAS"),
        row("P4", "DDD", "GO:0000004", aspect="C"),
    ])  # fmt: skip
    rows, syn = ar.read_annotations(p, ["P", "F"])
    assert rows == [
        ("UniProtKB:P1", "AAA", "GO:0000001", "IDA", 5, "PMID:5"),
        ("UniProtKB:P2", "BBB", "GO:0000004", "IEA", None, "GO_REF:0000043"),
        ("UniProtKB:P3", "CCC", "GO:0000004", "IDA", 5, "PMID:5"),
    ]  # fmt: skip
    assert syn == {"OLD1": "AAA"}  # ALIAS belongs to two genes, so it is ambiguous


def test_accessions_by_symbol_then_unambiguous_synonym():
    rows = [("UniProtKB:P1", "AAA", "GO:1", "IDA", None, "x"), ("UniProtKB:P9", "AAA", "GO:2", "IDA", None, "x")]  # fmt: skip
    assert ar.accessions(["AAA", "OLD1", "ZZZ"], rows, {"OLD1": "AAA"}) == [
        {"UniProtKB:P1", "UniProtKB:P9"}, {"UniProtKB:P1", "UniProtKB:P9"}, set(),
    ]  # fmt: skip


def test_early_pairs_match_by_accession_and_current_term():
    term_map = ar.read_obo_map(OBO.splitlines())
    # the pre-screen release knew the gene under another symbol and the term under an old id
    old = [("UniProtKB:P1", "OLDNAME", "GO:0000099", "IDA", 1, "PMID:1"), ("UniProtKB:P2", "BBB", "GO:0000002", "IMP", 2, "PMID:2")]  # fmt: skip
    pairs = ar.pair_set(old, term_map)
    assert pairs == {("UniProtKB:P1", "GO:0000001"), ("UniProtKB:P2", "GO:0000001")}
    base = [{"GO:0000001", "GO:0000004"}, {"GO:0000004"}, set()]
    acc = [{"UniProtKB:P1"}, {"UniProtKB:P2"}, set()]
    assert ar.early_sets(base, acc, pairs) == [{"GO:0000001"}, set(), set()]


def test_coverage_counts_genes_with_any_annotation_in_the_old_release():
    acc = [{"UniProtKB:P1"}, {"UniProtKB:P2", "UniProtKB:P7"}, set(), {"UniProtKB:P5"}]
    known = {"UniProtKB:P1", "UniProtKB:P7"}
    assert ar.covered(acc, known).tolist() == [True, True, False, False]


def test_reference_key_prefers_the_smallest_pubmed_id():
    assert ar.reference_key("PMID:200|PMID:100|GO_REF:0000033") == "PMID:100"
    assert ar.reference_key("GO_REF:0000043") == "GO_REF:0000043"
    assert ar.reference_key("Reactome:R-HSA-1|GO_REF:0000107") == "GO_REF:0000107"
    assert ar.reference_key("PMID:9|PMID:10") == "PMID:9"  # numeric, not alphabetical


def test_read_annotations_carries_the_reference_key(tmp_path):
    p = gaf(tmp_path / "b.gaf.gz", [row("P1", "AAA", "GO:0000001", ref="PMID:12|GO_REF:0000024"),
                                    row("P1", "AAA", "GO:0000004", ref="GO_REF:0000043", code="IEA")])  # fmt: skip
    rows, _ = ar.read_annotations(p, ["P"])
    assert [r[5] for r in rows] == ["PMID:12", "GO_REF:0000043"]
