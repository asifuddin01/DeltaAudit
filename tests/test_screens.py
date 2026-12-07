"""Gene lists and responses of the screens (paper/analysis/screens.py), written before the code."""

import sys
from pathlib import Path

import numpy as np
import pandas as pd
import pytest

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "paper/analysis"))
import screens as sc  # noqa: E402


def table(**cols):
    return pd.DataFrame(cols)


def test_parse_label_reads_gene_transcript_and_ensembl_id():
    assert sc.parse_label("10023_ZC3H18_P1P2_ENSG00000158545") == ("ZC3H18", "P1P2", "ENSG00000158545")  # fmt: skip
    assert sc.parse_label("77_HLA-A_P1_ENSG00000206503") == (
        "HLA-A",
        "P1",
        "ENSG00000206503",
    )
    # a gene symbol with an underscore keeps it
    assert sc.parse_label("5_FAM_X_P2_ENSG1") == ("FAM_X", "P2", "ENSG1")
    tag = "ENST00000432771.1,ENST00000448984.1"
    assert sc.parse_label(f"9_ABC_{tag}_ENSG2") == ("ABC", tag, "ENSG2")
    assert sc.is_control("non-targeting_00042") and not sc.is_control("1_A_P1_ENSG")


def test_strong_uses_strict_inequalities_and_needs_a_measured_knockdown():
    t = table(
        anderson_darling_counts=[51, 50, 51, 51, 51, 51, 51],
        num_cells_filtered=[26, 26, 25, 26, 26, 26, 26],
        fold_expr=[0.69, 0.69, 0.69, 0.70, np.nan, 0.0, 0.69],
        control_expr=[1.0, 1.0, 1.0, 1.0, 0.0, 1.0, 0.0],
    )
    assert sc.strong(t).tolist() == [True, False, False, False, False, True, False]


def test_rows_for_nodes_takes_the_single_strong_row_or_the_one_with_most_cells():
    genes = np.array(["A", "A", "B", "C", "C"])
    ok = np.array([False, True, True, True, True])
    cells = np.array([500.0, 40.0, 30.0, 60.0, 90.0])
    assert sc.rows_for_nodes(genes, ok, cells, ["B", "A", "C"]).tolist() == [2, 1, 4]
    with pytest.raises(ValueError, match="D"):
        sc.rows_for_nodes(genes, ok, cells, ["A", "D"])


def test_finite_columns_drops_a_column_with_any_missing_or_infinite_value():
    x = np.array([[1.0, np.nan, 2.0, 0.0], [1.0, 3.0, np.inf, 0.0]])
    assert sc.finite_columns(x).tolist() == [True, False, False, True]


def test_bh_count_is_the_number_of_benjamini_hochberg_rejections():
    assert sc.bh_count(np.array([0.01, 0.02, 0.03, 0.5])) == 3
    assert sc.bh_count(np.array([0.2, 0.3])) == 0
    # missing values are not tests
    assert sc.bh_count(np.array([0.001, np.nan, 0.9])) == 1


def test_z_deg_counts_tests_the_mean_z_score_and_leaves_out_the_target():
    x = np.zeros((2, 40))
    x[0, :10] = 1.0  # ten genes with mean z 1 over 25 cells: z = 5
    x[1, :10] = 0.1  # mean z 0.1 over 25 cells: z = 0.5, nothing
    cells = np.array([25.0, 25.0])
    assert sc.z_deg_counts(x, cells, np.array([-1, -1])).tolist() == [10, 0]
    # the target gene's own column does not count
    assert sc.z_deg_counts(x, cells, np.array([3, -1])).tolist() == [9, 0]
