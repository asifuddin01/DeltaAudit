"""Tests of the helpers of paper/analysis/provenance_card.py (no data needed)."""

import gzip
import sys
from pathlib import Path

import numpy as np

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "paper" / "analysis"))
import provenance_card as pc  # noqa: E402


def test_quartiles():
    assert pc.quartiles(np.arange(1, 6)) == [2.0, 3.0, 4.0]


def test_sha_table(tmp_path):
    f = tmp_path / "x.sha256"
    f.write_text("abc  data/raw/a.gz\ndef *data/raw/b.txt\n\n")
    assert pc.sha_table(f) == {"data/raw/a.gz": "abc", "data/raw/b.txt": "def"}


def test_header_dates_and_release(tmp_path):
    d = tmp_path / "goa_human_2021-12-15"
    d.mkdir()
    f = d / "goa_human.gaf.gz"
    with gzip.open(f, "wt") as g:
        g.write(
            "!gaf-version: 2.2\n!date-generated: 2021-12-16T19:33\n!generated-by: GOC\n"
        )
        g.write("!date-generated: 2021-11-15\nUniProtKB\tP1\tA\t\tGO:1\tPMID:1\tIDA\n")
        g.write("!date-generated: never read\n")
    assert pc.header_dates(f) == ["2021-12-16T19:33", "2021-11-15"]
    out = pc.release(f, {f.as_posix(): "abc"})
    assert out["release"] == "2021-12-15" and out["sha256"] == "abc"
    assert out["date_generated"] == ["2021-12-16T19:33", "2021-11-15"]
