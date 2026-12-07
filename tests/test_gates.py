"""Gates of section 3.11 (paper/analysis/gates.py) and the pooled bootstrap and power they use
(paper/analysis/provenance.py), written before the code."""

import math
import sys
from pathlib import Path
from statistics import NormalDist

import numpy as np
import pandas as pd
import pytest

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "paper/analysis"))
import gates  # noqa: E402
import provenance as pv  # noqa: E402


def test_pooled_bootstrap_of_one_screen_is_the_cluster_bootstrap():
    rng = np.random.default_rng(0)
    d, labels = rng.normal(size=60), rng.integers(0, 12, size=60)
    a = pv.pooled_cluster_means([d], [labels], 500, 3)
    assert np.allclose(a, pv.cluster_means(d, labels, 500, 3))
    # two identical screens pool to the same thing
    assert np.allclose(pv.pooled_cluster_means([d, d], [labels, labels], 500, 3), a)


def test_pooled_bootstrap_draws_union_clusters_once_for_all_screens():
    # union clusters 0, 1, 2; screen A has clusters 0 and 1, screen B clusters 1 and 2
    da, la = np.array([1.0, 2.0, 3.0]), np.array([0, 1, 1])
    db, lb = np.array([10.0, 20.0]), np.array([1, 2])
    draws = np.array([[0, 1, 2], [1, 1, 2], [0, 0, 2]])
    out = pv.pooled_from_draws([da, db], [la, lb], draws, n_clusters=3)
    # draw 1: A all genes (2.0), B both (15.0); draw 2: A cluster 1 twice (2.5), B 1 twice + 2 once
    # draw 3: A cluster 0 twice (1.0), B cluster 2 only (20.0)
    assert out.tolist() == pytest.approx([(2.0 + 15.0) / 2, (2.5 + (10 * 2 + 20) / 3) / 2, (1.0 + 20.0) / 2])  # fmt: skip


def test_equivalence_power_uses_the_t_interval_of_section_3_8():
    se, sd, p, k, m = 0.004, 0.003, 20, 273, 0.0195
    v_boot, v_plac = se**2, sd**2 * (1 + 1 / p)
    df = (v_boot + v_plac) ** 2 / (v_plac**2 / (p - 1) + v_boot**2 / (k - 1))
    t, s = pv.t_quantile(df), math.sqrt(v_boot + v_plac)
    assert pv.equivalence_power(se, sd, p, k, m) == pytest.approx(max(2 * NormalDist().cdf(m / s - t) - 1, 0))  # fmt: skip
    assert pv.equivalence_power(se, sd, p, k, 2 * m) > pv.equivalence_power(
        se, sd, p, k, m
    )
    assert pv.equivalence_power(0.05, sd, p, k, m) == 0.0


def table(**cols):
    return pd.DataFrame(cols)


def test_gene_list_is_the_strong_rule_then_30_cells_one_row_per_gene():
    t = table(
        label=["1_A_P1_E1", "2_A_P2_E1", "3_B_P1P2_E2", "4_C_P1P2_E3", "non-targeting_0001", "5_D_P1P2_E4"],  # fmt: skip
        anderson_darling_counts=[60, 70, 80, 10, 900, 55],
        num_cells_filtered=[40, 60, 28, 90, 500, 31],
        fold_expr=[0.2, 0.3, 0.1, 0.1, np.nan, 0.5],
        control_expr=[1.0, 1.0, 1.0, 1.0, np.nan, 2.0],
    )
    g = gates.gene_list(t, essential={"A"})
    assert g["gene"].tolist() == [
        "A",
        "D",
    ]  # B has too few cells, C is weak, the control is no gene
    assert g["label"].tolist() == [
        "2_A_P2_E1",
        "5_D_P1P2_E4",
    ]  # A: the strong row with most cells
    assert g["cells"].tolist() == [60, 31] and g["scored"].tolist() == [False, True]
    # the Nadig form: the z-test count at its own threshold
    t2 = t.rename(columns={"anderson_darling_counts": "z_deg_counts"})
    assert gates.gene_list(t2, deg="z_deg_counts", min_deg=65)["gene"].tolist() == ["A"]
    assert gates.gene_list(t)["scored"].all()


def test_pairs_above_counts_gene_pairs_at_the_neighbour_threshold():
    sets = [
        {"a", "b"},
        {"a", "c"},
        {"x"},
        {"a", "b", "c", "d", "e", "f", "g", "h", "i", "j", "k"},
    ]
    # J(0,1) = 1/3, J(0,3) = 2/11, J(1,3) = 2/11, others 0
    assert gates.pairs_above(sets, 0.1) == 3
    assert gates.pairs_above(sets, 0.2) == 1


def test_balance_and_sizes_and_distance():
    assert gates.balance(1000, [1040, 1030, 1050]) == {"restricted": 1000, "control_mean": 1040.0, "relative_gap": 0.04, "within": True}  # fmt: skip
    assert not gates.balance(1000, [1100, 1060])["within"]
    assert gates.discovery_size(400, 2000, 1070) == 214
    z = NormalDist().inv_cdf
    assert gates.g4_distance(0.03, 0.39) == pytest.approx(
        (z(0.975) + z(0.8)) * 0.03 / 0.39
    )


def test_pc8_order_of_sizes():
    a = {"beyond": True, "inside_share": 0.0}
    miss = {"beyond": False, "inside_share": 0.0}
    assert gates.pc8_verdict(smallest=a, largest=a) == "holds"
    assert gates.pc8_verdict(smallest=miss, largest=miss) == "fails"
    assert gates.pc8_verdict(smallest=miss, largest=a) == "every size"
    wide = {"beyond": True, "inside_share": 0.2}
    assert gates.pc8_verdict(smallest=wide, largest=a) == "every size"


def test_planted_blocks_group_new_terms_and_copied_terms_as_papers_would():
    base = [{"a"}, {"b"}, {"c"}]
    planted = [
        {"a", "PLANT:0:0", "PLANT:0:1"},
        {"b", "PLANT:0:0", "a"},
        {"c", "PLANT:0:1"},
    ]
    blocks = gates.planted_blocks(base, planted)
    assert {k: sorted(v) for k, v in blocks.items()} == {
        "PLANT:0:0": [(0, "PLANT:0:0"), (1, "PLANT:0:0")],
        "PLANT:0:1": [(0, "PLANT:0:1"), (2, "PLANT:0:1")],
        "COPY:1": [(1, "a")],
    }


def test_public_date_is_the_earlier_of_preprint_and_data_release():
    assert gates.public_date("2024-07-03", "2024-06-23") == "2024-06-23"
    assert gates.public_date("2021-12-17", "2022-06-09") == "2021-12-17"
    assert gates.public_date("2021-12-17", None) == "2021-12-17"


def test_date_check_needs_the_pre_screen_release_to_be_the_last_before_the_public_date():
    releases = ["2024-04-24", "2024-06-10", "2024-06-17", "2024-09-08"]
    ok = gates.date_check("2024-06-23", "2024-06-17", releases)
    assert ok == {"public_date": "2024-06-23", "last_release_before": "2024-06-17", "next_release": "2024-09-08", "matches": True}  # fmt: skip
    # a data release before 2024-06-17 would move the pre-screen release back
    assert (
        gates.date_check("2024-06-15", "2024-06-17", releases)["last_release_before"]
        == "2024-06-10"
    )
    assert not gates.date_check("2024-06-15", "2024-06-17", releases)["matches"]
    # a release on the public date itself is not before it
    assert gates.date_check("2024-06-17", "2024-06-17", releases)["matches"] is False


def test_registered_pre_screen_releases_follow_the_recorded_public_dates():
    """G2 on the real dates (no raw files needed): each pre-screen release in gates.PRE is the
    last GO release before the screen's public date, and its file is pinned."""
    import json

    root = Path(__file__).resolve().parents[1]
    screens = json.loads((root / "paper/analysis/dates.json").read_text())["screens"]
    pinned = (root / "data/checksums.sha256").read_text()
    for group, path in gates.PRE.items():
        d = screens[group]
        public = gates.public_date(
            d["first_public"], (d.get("data_release") or {}).get("date")
        )
        release = path.parent.name.split("_")[-1]
        assert gates.date_check(public, release, d["go_releases_near"]["dates"])[
            "matches"
        ], group
        assert f"  {path.as_posix()}\n" in pinned, f"{path} not pinned"
    # the GEO release (2024-05-05) is earlier than the Nadig preprint and its SRA reads
    assert gates.PRE["nadig"].parent.name == "goa_human_2024-04-24"
