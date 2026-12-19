"""The count of papers behind the RQ2 and RQ3 restrictions (paper/analysis/papers_per_restriction.py)
against hand-counted answers."""

import sys
from collections import Counter
from pathlib import Path

import pytest

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "paper/analysis"))
import papers_per_restriction as ppr  # noqa: E402


def test_concentration_counts_papers_and_shares():
    out = ppr.concentration(Counter({"a": 6, "b": 3, "c": 1}), without_paper=2)
    assert (
        out["pairs"] == 12 and out["papers"] == 3 and out["papers_with_one_pair"] == 1
    )
    assert out["largest_paper_pairs"] == 6
    assert out["share_of_largest"] == pytest.approx(0.5)
    assert out["share_of_five_largest"] == pytest.approx(10 / 12)


def test_concentration_without_papers():
    out = ppr.concentration(Counter(), without_paper=4)
    assert out["papers"] == 0 and out["pairs"] == 4 and out["share_of_largest"] == 0.0


def test_rq2_separates_pubmed_papers_from_other_references():
    real = {
        "PMID:5": [(0, "GO:1"), (1, "GO:1")],
        "PMID:9": [(2, "GO:2")],
        "GO_REF:0000033": [(0, "GO:3")] * 3,
    }
    out = ppr.rq2(real)
    assert (
        out["papers"] == 2 and out["pairs"] == 6 and out["pairs_without_a_paper"] == 3
    )
    assert (
        out["other_references"] == 1
        and out["largest_other_reference"] == "GO_REF:0000033"
    )
    assert out["share_of_largest"] == pytest.approx(2 / 6)
    assert out["share_of_largest_other_reference"] == pytest.approx(3 / 6)


def test_rq3_merges_aspects_of_one_paper_and_counts_pairs_without_one():
    real = {
        (7, "P"): [(0, "GO:1")],
        (7, "F"): [(1, "GO:2"), (2, "GO:2")],
        (8, "C"): [(0, "GO:4")],
        (0, "P"): [(3, "GO:5")],
    }
    out = ppr.rq3(real)
    assert (
        out["papers"] == 2 and out["pairs"] == 5 and out["pairs_without_a_paper"] == 1
    )
    assert out["largest_paper_pairs"] == 3 and out["share_of_largest"] == pytest.approx(
        3 / 5
    )


def test_codes_of_counts_late_rows_of_one_reference():
    flagged = [
        {"GO:1": [("IEA", "GO_REF:2", True), ("IDA", "PMID:4", True)]},
        {"GO:2": [("IEA", "GO_REF:2", False)]},
    ]
    assert ppr.codes_of(flagged, "GO_REF:2") == {"IEA": 1}
