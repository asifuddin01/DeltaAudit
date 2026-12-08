"""Building blocks of the provenance study (paper/analysis/provenance.py)."""

import sys
from pathlib import Path

import numpy as np
import pytest

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "paper/analysis"))
import provenance as pv  # noqa: E402

RNG = np.random.default_rng


def ann(**genes):
    """{gene: {term: [(code, pmid), ...]}} as one list per gene in the order given."""
    return list(genes.values())


def test_pair_survives_while_one_row_supports_it():
    a = ann(
        A={"GO:1": [("IMP", 10), ("IDA", 20)], "GO:2": [("IMP", 10)]},
        B={"GO:1": [("IEA", None)]},
    )
    assert pv.sets_where(a, lambda r: True) == [{"GO:1", "GO:2"}, {"GO:1"}]
    assert pv.sets_where(a, lambda r: r[0] not in {"IMP"}) == [{"GO:1"}, {"GO:1"}]
    # a row without a PubMed id cannot be dated, so a date filter keeps it
    old = pv.sets_where(a, lambda r: r[1] is None or r[1] < 15)
    assert old == [{"GO:1", "GO:2"}, {"GO:1"}]


def test_random_removal_takes_the_same_number_per_gene():
    sets = [{f"t{i}" for i in range(10)}, {"a", "b"}, set()]
    out = pv.remove_random(sets, [3, 5, 2], RNG(0))
    assert [len(s) for s in out] == [7, 0, 0]
    assert all(b <= a for a, b in zip(sets, out, strict=True))


def test_random_removal_can_be_restricted_to_eligible_terms():
    sets = [{"a", "b", "c"}]
    out = pv.remove_random(sets, [1], RNG(0), eligible=[{"b"}])
    assert out == [{"a", "c"}]


def test_thin_keeps_at_most_n_terms():
    assert [len(s) for s in pv.thin([{1, 2, 3}, {1}], [2, 5], RNG(0))] == [2, 1]


def test_cluster_folds_never_split_a_cluster_and_are_balanced():
    labels = np.repeat(np.arange(40), np.r_[np.full(30, 3), np.full(10, 11)])
    f = pv.cluster_folds(labels, 5, RNG(0))
    assert all(len(set(f[labels == c])) == 1 for c in set(labels))
    sizes = np.bincount(f)
    assert sizes.max() - sizes.min() <= 3


def test_random_folds_reproduce_the_given_sizes():
    f = pv.random_folds([3, 4, 5], RNG(0))
    assert sorted(np.bincount(f)) == [3, 4, 5]


def test_permutation_stays_within_strata():
    strata = np.array([0, 0, 0, 1, 1, 2])
    perm = pv.permute_within(strata, RNG(1))
    assert (strata[perm] == strata).all()
    assert sorted(perm) == list(range(6))


def test_neighbour_average_uses_the_k_most_similar_training_genes():
    s = np.zeros((4, 4))
    s[0, 1:] = [0.5, 0.25, 0.05]  # gene 0: 1 close, 2 further, 3 below the threshold
    y = np.array([[9.0, 9], [1, 0], [3, 2], [100, 100]])
    pred = pv.neighbour_average(s, y, np.array([0]), np.array([1, 2, 3]), k=2, tau=0.1)
    np.testing.assert_allclose(pred[0], (0.5 * y[1] + 0.25 * y[2]) / 0.75, atol=1e-6)
    one = pv.neighbour_average(s, y, np.array([0]), np.array([1, 2, 3]), k=1, tau=0.1)
    np.testing.assert_allclose(one[0], y[1], atol=1e-6)


def test_gene_without_neighbour_gets_the_training_mean():
    s = np.zeros((3, 3))
    y = np.array([[0.0, 0], [2, 4], [4, 8]])
    pred = pv.neighbour_average(s, y, np.array([0]), np.array([1, 2]), k=2, tau=0.1)
    np.testing.assert_allclose(pred[0], [3, 6])


@pytest.fixture
def world():
    """Responses shared inside clusters and nothing else; similarity 0.6 inside clusters."""
    rng = RNG(0)
    labels = np.repeat(np.arange(20), 6)
    centre = rng.normal(size=(20, 60))
    y = centre[labels] + 0.3 * rng.normal(size=(120, 60)) + rng.normal(size=60)
    s = np.where(labels[:, None] == labels[None], 0.6, 0.0)
    np.fill_diagonal(s, 0.0)
    return labels, y, s, np.ones_like(y, dtype=bool)


def test_skill_is_high_when_relatives_are_in_training_and_zero_when_they_are_not(world):
    labels, y, s, keep = world
    rng = RNG(3)
    cd = pv.cluster_folds(labels, 5, rng)
    rnd = pv.random_folds(np.bincount(cd), rng)
    assert pv.skill(s, y, keep, rnd, k=5, tau=0.1).mean() > 0.7
    # no similarity to any training gene: the fallback is the mean, and that scores 0
    assert (pv.skill(s, y, keep, cd, k=5, tau=0.1) == 0).all()


def test_null_prior_has_no_skill_and_benefit_is_the_difference(world):
    labels, y, s, keep = world
    folds = pv.random_folds(np.full(5, 24), RNG(4))
    perms = [pv.permute_within(np.zeros(120, int), RNG(i)) for i in range(10)]
    b = pv.benefit(s, y, keep, folds, perms, k=5, tau=0.1)
    full = pv.skill(s, y, keep, folds, k=5, tau=0.1)
    assert abs((full - b).mean()) < 0.1  # null skill near 0
    assert b.mean() > 0.6


def test_cluster_bootstrap_is_wider_than_the_naive_one_for_clustered_values():
    rng = RNG(5)
    labels = np.repeat(np.arange(30), 10)
    d = rng.normal(size=30)[labels] + 0.05 * rng.normal(size=300)
    se_c = pv.cluster_means(d, labels, 2000, 0).std()
    se_n = pv.cluster_means(d, np.arange(300), 2000, 0).std()
    assert se_c > 2 * se_n


def test_widening_adds_the_variance_of_the_random_removal():
    boot = RNG(0).normal(0.0, 0.01, 20000)
    wide = pv.widen(boot, sd_draws=0.02, n_draws=4, seed=1)
    expected = np.sqrt(0.01**2 + 0.02**2 * (1 + 1 / 4))
    assert wide.std() == pytest.approx(expected, rel=0.05)
    assert wide.mean() == pytest.approx(0.0, abs=0.001)
    assert pv.widen(boot, 0.0, 4, 1) == pytest.approx(
        boot
    )  # no draw variance, no change


def test_placebo_adjust_widens_by_the_spread_between_placebos():
    """Amendment 4: the variance added is the one over placebo restrictions, not over removals."""
    boot = RNG(0).normal(0.0, 0.01, 20000)
    placebo = RNG(1).normal(0.004, 0.02, 20)
    wide = pv.placebo_adjust(boot, placebo, calibrate=False, seed=2)
    sd = placebo.std(ddof=1)
    assert wide.std() == pytest.approx(np.sqrt(0.01**2 + sd**2), rel=0.05)
    assert wide.mean() == pytest.approx(
        0.0, abs=0.001
    )  # not calibrated: the centre stays


def test_placebo_adjust_calibrates_by_the_placebo_mean_and_its_uncertainty():
    """Amendment 6: the mean over placebos is subtracted, and sigma^2 (1 + 1/P) is added."""
    boot = RNG(0).normal(0.0, 0.01, 20000)
    placebo = RNG(1).normal(0.004, 0.02, 20)
    cal = pv.placebo_adjust(boot, placebo, calibrate=True, seed=2)
    sd, n = placebo.std(ddof=1), len(placebo)
    assert cal.mean() == pytest.approx(-placebo.mean(), abs=0.001)
    assert cal.std() == pytest.approx(np.sqrt(0.01**2 + sd**2 * (1 + 1 / n)), rel=0.05)


def test_placebo_adjust_is_reproducible_and_inert_without_spread():
    boot = RNG(0).normal(0.0, 0.01, 2000)
    placebo = RNG(1).normal(0.0, 0.02, 20)
    assert np.array_equal(
        pv.placebo_adjust(boot, placebo, False, 3),
        pv.placebo_adjust(boot, placebo, False, 3),
    )
    flat = np.full(20, 0.003)
    assert pv.placebo_adjust(boot, flat, calibrate=False, seed=3) == pytest.approx(boot)
    assert pv.placebo_adjust(boot, flat, calibrate=True, seed=3) == pytest.approx(
        boot - 0.003
    )


def test_needs_calibration_is_criterion_a_of_the_block_placebo():
    assert pv.needs_calibration(0.0039, margin=0.021)  # 18.6% of the margin
    assert not pv.needs_calibration(-0.00034, margin=0.021)  # 1.6%
    assert pv.needs_calibration(-0.0025, margin=0.021)  # either sign
    assert not pv.needs_calibration(0.002, margin=0.021)  # below 10%


def test_tost_p_value():
    boot = RNG(0).normal(0.0, 0.01, 20000)
    assert pv.tost_p(boot, 0.05) < 0.001
    assert pv.tost_p(boot, 0.01) > 0.05
    assert pv.tost_p(boot + 0.05, 0.05) > 0.4  # the truth sits on the margin


def test_two_sided_p_value():
    boot = RNG(0).normal(0.0, 0.01, 20000)
    assert pv.two_sided_p(boot + 0.03, 0.03) < 0.01
    assert pv.two_sided_p(boot + 0.001, 0.001) > 0.5


def test_slope_bootstrap_recovers_a_planted_slope():
    rng = RNG(1)
    labels = np.repeat(np.arange(60), 5)
    x = rng.normal(size=300)
    z = rng.normal(size=300)
    y = 0.5 * x + 2 * z + 0.2 * rng.normal(size=300)
    boot = pv.cluster_slopes(np.column_stack([np.ones(300), x, z]), y, labels, 2000, 0)
    assert abs(boot[:, 1].mean() - 0.5) < 0.05
    assert boot[:, 1].std() < 0.05


def test_power_helpers():
    assert pv.mde(0.01) == pytest.approx(0.028, abs=0.001)
    assert pv.tost_power(0.01, 0.05) > 0.99
    assert pv.tost_power(0.05, 0.05) < 0.1


# --- the decision rule: simultaneous intervals (section 3.8) ------------------------------
def test_decide_reads_the_interval_against_zero():
    boot = RNG(0).normal(0.0, 0.01, 20000)
    assert pv.decide(boot + 0.05) == "above"
    assert pv.decide(boot - 0.05) == "below"
    assert pv.decide(boot + 0.01) == "undecided"


def test_decide_margin_outcomes():
    boot = RNG(0).normal(0.0, 0.002, 20000)
    b = np.full(20000, 0.4)  # margin 0.05 * 0.4 = 0.02
    assert pv.decide_margin(boot, b, 0.05) == "inside"
    assert pv.decide_margin(boot + 0.05, b, 0.05) == "above"
    assert pv.decide_margin(boot - 0.05, b, 0.05) == "below"
    assert pv.decide_margin(boot + 0.02, b, 0.05) == "undecided"  # on the margin


def test_margin_uncertainty_widens_the_decision():
    rng = RNG(0)
    boot = rng.normal(0.018, 0.0005, 20000)
    assert pv.decide_margin(boot, np.full(20000, 0.4), 0.05) == "inside"
    assert pv.decide_margin(boot, rng.normal(0.4, 0.1, 20000), 0.05) == "undecided"


def test_family_wise_error_at_the_worst_truths():
    """RQ1 and RQ4 at zero, RQ2 and RQ3 on the margin: every decision is then a wrong one."""
    rng, n, se, b, delta = RNG(7), 1000, 0.01, np.full(2000, 0.4), 0.05
    truth = np.array([0.0, delta * 0.4, -delta * 0.4, 0.0])
    wrong = 0
    for _ in range(n):
        est = rng.normal(truth, se)
        boot = rng.normal(est[:, None], se, (4, 2000))
        bad = pv.decide(boot[0]) != "undecided" or pv.decide(boot[3]) != "undecided"
        bad |= pv.decide_margin(boot[1], b, delta) in ("inside", "above")
        bad |= pv.decide_margin(boot[2], b, delta) in ("inside", "below")
        wrong += bad
    assert wrong / n <= 0.05 + 3 * np.sqrt(0.05 * 0.95 / n)


# --- controls of the tests (paper/analysis/positive_controls.py) --------------------------
def test_remove_other_spares_the_restricted_terms():
    full = [{f"t{i}" for i in range(6)}, {"a", "b", "c"}]
    kept = [{"t0", "t1", "t2", "t3"}, {"a"}]  # gene 0 loses 2 terms, gene 1 loses 2
    for seed in range(20):
        out = pv.remove_other(full, kept, [2, 2], RNG(seed))
        assert {"t4", "t5"} <= out[0] and len(out[0]) == 4  # restricted terms stay
        assert out[1] == {"b", "c"}  # fewer other terms than lost: all of them go
    eligible = [{"t0", "t1"}, {"a"}]
    out = pv.remove_other(full, kept, [2, 1], RNG(0), eligible)
    assert out[0] == {"t2", "t3", "t4", "t5"}  # only eligible kept terms can go
    assert full[0] == {f"t{i}" for i in range(6)}  # the input is untouched


def _matched_world():
    """Ten genes; common term c0 on all, c1 on 8, rare pairs r0..r4 (frequency 2 each), one late group."""
    full = [{"c0"} for _ in range(10)]
    for i in range(8):
        full[i] |= {"c1"}
    for g, i in enumerate(range(0, 10, 2)):
        full[i] |= {f"r{g}", f"q{g}"}
        full[i + 1] |= {f"r{g}", f"q{g}"}
    return full


def test_remove_matched_keeps_as_many_terms_as_the_restriction():
    full = _matched_world()
    kept = [s - {"r0"} if i in (0, 1) else set(s) for i, s in enumerate(full)]
    for seed in range(10):
        out = pv.remove_matched(full, kept, RNG(seed))
        assert [len(a) for a in out] == [len(k) for k in kept]
        assert "r0" in out[0] and "r0" in out[1]  # the restricted term stays
        assert all(out[i] == full[i] for i in range(2, 10))  # others are untouched
        assert full == _matched_world()  # the input is untouched


def test_remove_matched_replaces_a_term_by_the_one_closest_in_frequency():
    full = _matched_world()
    kept = [s - {"r0"} if i in (0, 1) else set(s) for i, s in enumerate(full)]
    for seed in range(10):
        out = pv.remove_matched(full, kept, RNG(seed))
        # r0 is on 2 genes, q0 too (the only other term as rare); c0 and c1 are far more frequent
        assert full[0] - out[0] == {"q0"}
        assert full[1] - out[1] == {"q0"}


def test_remove_matched_uses_one_order_of_ties_for_all_genes():
    # two genes that lose the same term and have the same other rare terms lose the same substitute
    full = [{"x", "a", "b", "c"}, {"x", "a", "b", "c"}, {"a"}, {"b"}, {"c"}, {"x"}]
    kept = [s - {"x"} if i < 2 else set(s) for i, s in enumerate(full)]
    gone = []
    for seed in range(20):
        out = pv.remove_matched(full, kept, RNG(seed))
        lost = [full[i] - out[i] for i in (0, 1)]
        assert lost[0] == lost[1] and len(lost[0]) == 1
        gone.append(next(iter(lost[0])))
    assert len(set(gone)) > 1  # but the ties are broken at random between draws


def test_remove_matched_honours_the_pool_and_still_matches_the_size():
    full = [{"x", "y", "a", "b", "c"}, {"x", "a"}]
    kept = [{"a", "b", "c"}, {"a"}]  # gene 0 loses x and y, gene 1 loses x
    eligible = [
        {"a"},
        set(),
    ]  # gene 0 may lose only a; gene 1 has no eligible other term
    for seed in range(10):
        out = pv.remove_matched(full, kept, RNG(seed), eligible)
        assert [len(a) for a in out] == [3, 1]
        assert (
            "a" not in out[0] and {"b", "c"} <= out[0]
        )  # one substitute and one late term
        assert out[1] in ({"a"}, {"x"})  # nothing to substitute: a restricted term goes


def test_block_placebo_flags_whole_blocks_of_matching_size_and_never_the_restricted_pairs():
    import positive_controls as pc

    # papers 1..30 annotate one pair each, papers 100..104 annotate five; restricted: papers 200 (5) and 201 (1)
    ann = [{} for _ in range(60)]
    for p in range(1, 31):
        ann[p - 1][f"T{p}"] = [("IDA", p)]
    for k, p in enumerate(range(100, 105)):
        for j in range(5):
            ann[30 + 5 * k + j][f"U{p}"] = [("IDA", p)]
    for j in range(5):
        ann[j]["L"] = [("IDA", 200)]
    ann[59]["M"] = [("IDA", 201)]
    full = [set(d) for d in ann]
    late = lambda r: r[1] >= 200  # noqa: E731
    real, cand = pc.blocks(ann, late)
    assert sorted(len(v) for v in real.values()) == [1, 5]
    for seed in range(10):
        flagged = pc.block_placebo(real, cand, full, RNG(seed), nearest=3)
        assert len(flagged) in (6,)  # one block of 5 and one of 1
        assert not any(t in ("L", "M") for _, t in flagged)  # restricted pairs stay
        by = [{t for i, t in flagged if i == g} for g in range(60)]
        assert all(b <= full[g] for g, b in enumerate(by))


def test_planted_terms_are_shared_by_the_gene_and_its_partners_only():
    import positive_controls as pc

    base = [{f"g{i}"} for i in range(5)]
    similar = np.array([[j for j in range(5) if j != i][:3] for i in range(5)])
    out = pc.planted(base, similar, 0.2, 2, RNG(0))  # one gene, two terms
    planted = [i for i in range(5) if any("PLANT" in t for t in out[i])]
    assert len(planted) == 4  # the gene and its three partners
    terms = set.union(*[{t for t in out[i] if "PLANT" in t} for i in planted])
    assert len(terms) == 2
    assert base == [{f"g{i}"} for i in range(5)]  # the input is untouched


def test_label_of_interval():
    import positive_controls as pc

    assert pc.label_of(-0.3, -0.1) == "below"
    assert pc.label_of(0.1, 0.3) == "above"
    assert pc.label_of(-0.1, 0.1) == "undecided"


def test_matched_fraction_plants_the_real_number_of_pairs():
    """PC7 (pilot_amendment_7.md): 4m pairs per planted gene, as many planted genes as fit the pairs."""
    import positive_controls as pc

    n = 200
    base = [{f"g{i}"} for i in range(n)]
    similar = np.array([[(i + k) % n for k in (1, 2, 3)] for i in range(n)])
    for pairs, m in ((440, 1), (440, 3), (1160, 10)):
        out = pc.planted(base, similar, pc.matched_fraction(pairs, m, n), m, RNG(0))
        added = sum(len(a) - len(b) for a, b in zip(out, base, strict=True))
        assert added == 4 * m * round(pairs / (4 * m))


def test_matched_fraction_plants_at_most_every_gene():
    """Deviation 1 after step 1 (2026-12-08): a restriction larger than 4m pairs per gene of the
    screen plants every gene, as copied_genes does (Amendment 8); smaller ones are unchanged.
    """
    import positive_controls as pc

    assert pc.matched_fraction(5527, 1, 1070) == 1.0
    assert pc.matched_fraction(3380, 1, 1070) == round(3380 / 4) / 1070
    n = 50
    base = [{f"g{i}"} for i in range(n)]
    similar = np.array([[(i + k) % n for k in (1, 2, 3)] for i in range(n)])
    out = pc.planted(base, similar, pc.matched_fraction(10 * n, 1, n), 1, RNG(0))
    assert all(any(t.startswith("PLANT:") for t in a) for a in out)


# --- Amendment 8: PC8 and the interval of section 3.8 -------------------------------------
def test_widened_t_interval_uses_satterthwaite_degrees_of_freedom():
    from scipy.stats import t as student_t

    level = pv.FAMILY_LEVEL
    q = 1 - (1 - level) / 2
    boot = np.array([-1.0, 1.0] * 50)  # variance 100/99
    # no placebo spread: the bootstrap part alone, with clusters - 1 degrees of freedom
    lo, hi = pv.widened_t_interval(0.5, boot, 0.0, 20, 31, level)
    half = student_t.ppf(q, 30) * np.sqrt(boot.var(ddof=1))
    assert (lo, hi) == pytest.approx((0.5 - half, 0.5 + half))
    # no bootstrap spread: the placebo part alone, sigma^2 (1 + 1/P) with P - 1 degrees of freedom
    lo, hi = pv.widened_t_interval(0.0, np.zeros(100), 2.0, 20, 31, level)
    half = student_t.ppf(q, 19) * 2.0 * np.sqrt(1 + 1 / 20)
    assert (lo, hi) == pytest.approx((-half, half))
    # both parts: wider than either alone, and narrower than with the smaller df on the sum
    lo, hi = pv.widened_t_interval(0.0, boot, 1.0, 20, 31, level)
    v = boot.var(ddof=1) + 1.0 * (1 + 1 / 20)
    assert student_t.ppf(q, 1e9) * np.sqrt(v) < hi < student_t.ppf(q, 19) * np.sqrt(v)


def test_decide_interval_against_the_margin():
    assert pv.decide_interval(-0.01, 0.01, 0.02) == "inside"
    assert pv.decide_interval(0.03, 0.05, 0.02) == "above"
    assert pv.decide_interval(-0.05, -0.03, 0.02) == "below"
    assert pv.decide_interval(-0.01, 0.03, 0.02) == "undecided"
    assert pv.decide_interval(0.01, 0.05, 0.02) == "undecided"


def test_decide_margin_t_reads_both_contrasts_with_the_placebo_spread():
    from scipy.stats import t as student_t

    level, b, delta = pv.FAMILY_LEVEL, 0.4, 0.05
    margin = delta * b
    flat = np.zeros(200)  # no bootstrap spread: P - 1 degrees of freedom
    placebo = np.array([-0.001, 0.001] * 10)
    t_19 = student_t.ppf(1 - (1 - level) / 2, 19)
    half = t_19 * placebo.std(ddof=1) * np.sqrt(1 + 1 / 20)
    assert half < margin

    def call(theta, placebo=placebo, calibrate=False):
        return pv.decide_margin_t(
            theta, b, theta + flat, b + flat, placebo, calibrate, delta, 101, level
        )

    assert call(0.0) == "inside"
    assert call(margin - half * 0.99) == "undecided"
    assert call(margin + half * 1.01) == "above"
    assert call(-margin - half * 1.01) == "below"
    assert call(-margin + half * 0.99) == "undecided"
    # calibrated: the placebo mean is taken off the estimate, not off the bootstrap's spread
    assert call(0.05, placebo + 0.05) == "above"
    assert call(0.05, placebo + 0.05, calibrate=True) == "inside"
    # the margin's own bootstrap spread widens both contrasts
    wide = np.array([-1.0, 1.0] * 100)
    assert (
        pv.decide_margin_t(0.0, b, flat, b + wide, placebo, False, delta, 101, level)
        == "undecided"
    )


def test_shuffled_cluster_folds_keep_clusters_whole_and_vary_the_large_ones():
    sizes = [60, 50, 40, 30] + [3] * 40 + [1] * 60
    labels = np.repeat(np.arange(len(sizes)), sizes)
    rng = RNG(5)
    rng.shuffle(labels)
    together = 0
    for seed in range(40):
        f = pv.shuffled_cluster_folds(labels, 5, RNG(seed))
        for c in np.unique(labels):
            assert len(set(f[labels == c])) == 1  # a cluster is never split
        counts = np.bincount(f, minlength=5)
        assert counts.sum() == len(labels) and counts.max() - counts.min() <= max(sizes)
        big = [f[labels == c][0] for c in range(4)]
        together += len(set(big)) < 4
    # the four largest clusters do not land the same way every time
    assert 0 < together < 40
    first, again = (pv.shuffled_cluster_folds(labels, 5, RNG(1)) for _ in range(2))
    assert np.array_equal(first, again)


def test_calibration_brings_the_placebo_mean_to_zero():
    placebo = np.array([0.004, 0.001, 0.007, 0.0035, 0.0045])
    calibrated = [pv.calibrate(x, placebo) for x in placebo]
    assert np.mean(calibrated) == pytest.approx(0.0, abs=1e-15)
    assert pv.calibrate(0.02, placebo) == pytest.approx(0.02 - placebo.mean())
    assert pv.calibrate(0.02, placebo, on=False) == 0.02


def test_sparse_neighbour_average_gives_the_dense_predictions():
    rng = RNG(11)
    n, p = 60, 30
    s = rng.random((n, n)) * (rng.random((n, n)) < 0.15)
    s = np.round(s, 1)  # many exact ties, so the tie-breaker matters
    s = np.triu(s, 1) + np.triu(s, 1).T
    s[5] = 0.0  # a gene without any neighbour falls back to the training mean
    s[:, 5] = 0.0
    y = rng.normal(size=(n, p))
    tie = pv._tie_breaker(s.shape)
    folds = np.arange(n) % 5
    for f in range(5):
        test, train = np.flatnonzero(folds == f), np.flatnonzero(folds != f)
        for k, tau in ((20, 0.1), (3, 0.0), (100, 0.2)):
            dense = pv.neighbour_average_dense(s, y, test, train, k, tau, tie)
            sparse = pv.neighbour_average(s, y, test, train, k, tau, tie)
            assert np.allclose(sparse, dense, rtol=1e-12, atol=1e-12)
    keep = np.ones((n, p), bool)
    a = pv.skill(s, y, keep, folds, 20, 0.1)
    b = pv.skill(s, y, keep, folds, 20, 0.1, dense=True)
    assert np.allclose(a, b, rtol=1e-12, atol=1e-12)


def test_exact_interval_of_a_rate():
    assert pv.exact_interval(3, 20) == pytest.approx((0.0321, 0.3789), abs=1e-4)
    assert pv.exact_interval(0, 20)[0] == 0.0 and pv.exact_interval(20, 20)[1] == 1.0


def test_copied_terms_come_from_the_partners_rarest_first():
    import positive_controls as pc

    # gene 0 has its own term; its partners 1, 2, 3 carry terms of different frequency
    base = [{"own"}, {"a", "b", "c"}, {"a", "d"}, {"e"}, {"a", "b"}, {"x"}]
    similar = np.array(
        [[1, 2, 3], [0, 2, 3], [0, 1, 3], [0, 1, 2], [0, 1, 2], [0, 1, 2]]
    )
    out = pc.planted_copies(base, similar, 6, 2, RNG(0))  # every gene, two copied terms
    # gene 0: from partner 1 the two least frequent of a (3), b (2), c (1): c and b
    assert out[0] - base[0] == {"c", "b"}
    # gene 3 takes from partner 0 ("own") and then partner 1 (c, the rarest there)
    assert out[3] - base[3] == {"own", "c"}
    # copied terms are always terms the gene did not have, and never new ones
    every = set.union(*base)
    for a, b in zip(out, base, strict=True):
        assert b <= a and (a - b) <= every and len(a - b) <= 2
    assert base[0] == {"own"}  # the input is untouched


def test_copied_genes_match_the_real_number_of_pairs():
    import positive_controls as pc

    assert pc.copied_genes(440, 3, 1070) == 147
    assert pc.copied_genes(1160, 10, 1070) == 116
    assert pc.copied_genes(1160, 1, 1070) == 1070  # capped at the number of genes


def _rows(est, inside, n):
    """PC8 rows: estimate, decisions (t, percentile), TOST at 5%, difference at 95%, half-width."""
    return [
        [est, "inside" if i < inside else "below", "below", False, True, 0.01]
        for i in range(n)
    ]


def test_pc8_extends_only_configurations_beyond_the_margin():
    import positive_controls as pc

    # first stage not finished; beyond the margin: extend; inside the margin: stop
    assert pc.pc8_target(_rows(-0.03, 0, 5), 20, 100, 0.021) == 20
    assert pc.pc8_target(_rows(-0.03, 0, 20), 20, 100, 0.021) == 100
    assert pc.pc8_target(_rows(-0.01, 0, 20), 20, 100, 0.021) == 20


def test_pc8_summary_applies_the_rewritten_g8():
    import positive_controls as pc

    met = pc.pc8_summary(_rows(-0.03, 5, 100), 0.021, 20, 100)
    assert met["beyond_margin"] and met["meets_g8"]
    assert met["decision_t"]["inside"] == 0.05
    assert met["inside_t_exact95"][0] < 0.05 < met["inside_t_exact95"][1]
    # 15% equivalence; inside the margin; only 20 replicates
    for rows in (_rows(-0.03, 15, 100), _rows(-0.01, 0, 20), _rows(-0.03, 0, 20)):
        assert not pc.pc8_summary(rows, 0.021, 20, 100)["meets_g8"]


def test_benefit_matches_an_independent_implementation():
    """provenance.benefit against independent_check.py, written from the plan's text alone."""
    import independent_check as ic

    sets = [ic.TERMS[g] for g in ic.GENES]
    s = pv.similarity(sets)
    mine = np.array(ic.similarity())
    off = ~np.eye(len(sets), dtype=bool)
    assert np.allclose(s[off], mine[off])
    y = np.array([ic.Y[g] for g in ic.GENES], dtype=float)
    keep = np.array([[m != g for m in ic.MEASURED] for g in ic.GENES])
    folds = np.array([ic.FOLD[g] for g in ic.GENES])
    got = pv.benefit(s, y, keep, folds, [np.array(ic.PERM)], ic.K, ic.TAU)
    assert np.allclose(got, ic.benefits(), atol=1e-12)


def test_blocks_by_reference_key_late_pairs_and_single_reference_candidates():
    # rows: (code, reference key, late)
    ann = [
        {"a": [("IDA", "PMID:5", True), ("IEA", "GO_REF:1", True)], "b": [("IEA", "GO_REF:2", False)]},
        {"c": [("IDA", "PMID:7", False), ("TAS", "PMID:9", False)], "d": [("IDA", "PMID:10", False)],
         "e": [("IEA", "GO_REF:2", True)]},
    ]  # fmt: skip
    real, cand = pv.blocks_by_reference(ann, lambda r: r[2])
    assert dict(real) == {"PMID:5": [(0, "a")], "GO_REF:2": [(1, "e")]}
    # c has two references, so it is no candidate; b and d have one each
    assert dict(cand) == {"GO_REF:2": [(0, "b")], "PMID:10": [(1, "d")]}


def test_block_matched_fills_each_block_without_exceeding_it_and_uses_a_candidate_once():
    full = [
        {"t1", "t2", "t3", "u1", "u2"},
        {"t1", "t2", "u1", "v1"},
        {"t3", "u2", "v1", "w1"},
    ]
    real = {"r1": [(0, "x1"), (1, "x2"), (2, "x3")], "r2": [(0, "y1"), (1, "y2")]}
    cand = {"c1": [(0, "t1"), (1, "t1"), (0, "t2")], "c2": [(0, "u1"), (1, "u1")],
            "c3": [(0, "t3"), (2, "t3"), (2, "u2"), (0, "u2"), (1, "v1")], "c4": [(2, "w1")]}  # fmt: skip
    for seed in range(5):
        got = pv.block_matched(real, cand, full, RNG(seed), nearest=1)
        # r1 needs 3 and takes c1 (3 pairs); r2 needs 2 and takes c2; c3 is too large for either
        assert got == set(cand["c1"]) | set(cand["c2"])
    # a block that no candidate fits stays short; filling stops before it would exceed the need
    assert pv.block_matched({"r": [(0, "x")] * 2}, {"big": cand["c3"]}, full, RNG(0), nearest=1) == set()  # fmt: skip
    four = {"r": [(0, "x1"), (0, "x2"), (1, "x3"), (2, "x4")]}
    got = pv.block_matched(
        four, {"a": cand["c2"], "c": cand["c1"]}, full, RNG(0), nearest=1
    )
    assert got == set(
        cand["c1"]
    )  # 3 of 4: the nearest size first, then nothing fits the last pair
