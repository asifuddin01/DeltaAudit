"""Pseudobulk of the Nadig screens from single cells (paper/analysis/nadig.py), written before the code."""

import sys
from pathlib import Path

import numpy as np
import pandas as pd
import pytest

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "paper/analysis"))
import nadig  # noqa: E402
import screens as sc  # noqa: E402

GENES = np.array(["AAA", "BBB", "CCC", "DDD"])


def cells(seed: int = 0):
    """Two gem groups; controls in both; perturbations of AAA and CCC; one cell of two perturbations."""
    rng = np.random.default_rng(seed)
    labels = ["non-targeting"] * 12 + ["1_AAA_P1P2_ENSG1"] * 6 + ["2_CCC_P1_ENSG3"] * 5 + ["3_DDD_P1_ENSG4"]  # fmt: skip
    group = np.array([1, 2] * 6 + [1, 1, 1, 2, 2, 2] + [1, 2, 1, 2, 1] + [1])
    x = rng.poisson(5.0, size=(len(labels), len(GENES))).astype(float)
    x[12:18, 0] = rng.poisson(1.0, size=6)  # AAA knocked down in its own cells
    obs = pd.DataFrame({
        "gene_transcript": labels, "batch": group,
        "perturbation": ["control"] * 12 + ["AAA"] * 6 + ["CCC"] * 5 + ["DDD+EEE"],
        "nperts": [0] * 12 + [1] * 11 + [2],
    })  # fmt: skip
    return x, obs


def test_scale_brings_every_cell_to_the_same_total():
    x = np.array([[1.0, 3.0], [2.0, 2.0]])
    assert np.allclose(nadig.scale(x, 10.0).sum(axis=1), 10.0)


def test_zscore_uses_the_controls_of_the_same_gem_group_and_zero_where_they_do_not_vary():
    x = np.array(
        [[1.0, 5.0], [3.0, 5.0], [10.0, 1.0], [14.0, 1.0], [2.0, 9.0], [12.0, 1.0]]
    )
    group = np.array([1, 1, 2, 2, 1, 2])
    control = np.array([True, True, True, True, False, False])
    mean, sd, n = nadig.control_moments(*nadig.control_sums(x, group, control, [1, 2]))
    z = nadig.zscore(x[4:], np.array([0, 1]), mean, sd)
    assert z[0, 0] == pytest.approx((2.0 - 2.0) / np.std([1.0, 3.0], ddof=1))
    assert z[1, 0] == pytest.approx((12.0 - 12.0) / np.std([10.0, 14.0], ddof=1))
    assert (
        z[0, 1] == 0.0 and z[1, 1] == 0.0
    )  # controls of gene 2 do not vary in either group
    assert n.tolist() == [2, 2]


def test_pseudobulk_in_chunks_equals_the_direct_computation():
    x, obs = cells()
    out = {c: nadig.pseudobulk(lambda i, j: x[i:j], obs, GENES, chunk=c, seed=7) for c in (1, 5, 100)}  # fmt: skip
    for c in (1, 5):
        for key in ("mean_z", "half_a", "half_b"):
            assert np.allclose(out[c][key], out[100][key])
        assert out[c]["table"].equals(out[100]["table"])
    res = out[100]
    t = res["table"]
    # one row per single perturbation; the cell of two perturbations and the controls are not rows
    assert t["label"].tolist() == ["1_AAA_P1P2_ENSG1", "2_CCC_P1_ENSG3"]
    assert t["num_cells_filtered"].tolist() == [6, 5]
    # direct computation of the mean z-score of AAA's cells
    s = nadig.scale(x, nadig.TARGET)
    ctrl = np.arange(12)
    z = np.zeros((6, len(GENES)))
    for k, i in enumerate(range(12, 18)):
        same = ctrl[obs["batch"].to_numpy()[ctrl] == obs["batch"][i]]
        mu, sd = s[same].mean(axis=0), s[same].std(axis=0, ddof=1)
        z[k] = np.where(sd > 0, (s[i] - mu) / np.where(sd > 0, sd, 1), 0.0)
    assert np.allclose(res["mean_z"][0], z.mean(axis=0))
    # knockdown: target's scaled expression in the perturbation's cells over all control cells
    assert t["control_expr"].iloc[0] == pytest.approx(s[ctrl, 0].mean())
    assert t["fold_expr"].iloc[0] == pytest.approx(
        s[12:18, 0].mean() / s[ctrl, 0].mean()
    )
    # the halves split the cells and average back to the whole
    na, nb = res["n_half"][0]
    assert na + nb == 6 and min(na, nb) >= 1
    assert np.allclose(
        (res["half_a"][0] * na + res["half_b"][0] * nb) / 6, res["mean_z"][0]
    )
    # the z-test count is screens.z_deg_counts on the pseudobulk, target left out
    target = np.array([0, 2])
    assert t["z_deg_counts"].tolist() == sc.z_deg_counts(res["mean_z"].astype(float), t["num_cells_filtered"].to_numpy(float), target).tolist()  # fmt: skip


def test_split_half_and_pseudobulk_reliability():
    rng = np.random.default_rng(3)
    signal = rng.normal(size=500)
    n = 40
    a = signal + rng.normal(scale=np.sqrt(2 / n), size=500)
    b = signal + rng.normal(scale=np.sqrt(2 / n), size=500)
    keep = np.ones(500, bool)
    r = sc.split_half(a[None], b[None], keep[None])[0]
    est = sc.pseudobulk_reliability(((a + b) / 2)[None], np.array([n]), keep[None])[0]
    expected = 1 / (1 + 1 / n)  # signal variance 1, noise variance 1/n
    assert r == pytest.approx(expected, abs=0.03) and est == pytest.approx(
        expected, abs=0.03
    )
    # a profile of pure noise has no reliability
    noise = rng.normal(scale=1 / np.sqrt(n), size=500)
    assert sc.pseudobulk_reliability(noise[None], np.array([n]), keep[None])[0] < 0.1
