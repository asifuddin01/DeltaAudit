"""The secondary analyses (paper/analysis/secondary.py): their pure functions against known answers or
brute force, and a whole run of every item on a small synthetic world."""

import json
import sys
from pathlib import Path

import numpy as np

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "paper/analysis"))
import confirmatory as cf  # noqa: E402
import provenance as pv  # noqa: E402
import secondary as s2  # noqa: E402
from graph_premise import MIN_J, TOP_K  # noqa: E402


def world(n=24, p=30, n_terms=12, seed=0):
    rng = np.random.default_rng(seed)
    terms = [f"GO:{j:07d}" for j in range(n_terms)]
    sets = [
        set(rng.choice(terms, size=int(rng.integers(1, 6)), replace=False))
        for _ in range(n)
    ]
    y = rng.normal(size=(n, p))
    keep = np.ones((n, p), bool)
    keep[np.arange(n), rng.integers(0, p, n)] = False
    return sets, y, keep, cf.equal_folds(n, rng)


def test_remove_matched_aspect_keeps_counts_and_prefers_the_same_aspect():
    full = [{"A1", "A2", "B1", "B2"}, {"A1", "B1", "B2"}, {"A2", "B2"}]
    kept = [{"A2", "B1", "B2"}, {"B1", "B2"}, {"A2", "B2"}]
    aspect = {"A1": "P", "A2": "P", "B1": "F", "B2": "F"}
    fb: list = []
    out = s2.remove_matched_aspect(full, kept, np.random.default_rng(0), aspect, fb)
    assert [len(o) for o in out] == [len(k) for k in kept]
    assert out[0] == {
        "A1",
        "B1",
        "B2",
    }  # A1 restricted, A2 (same aspect) removed in its place
    assert (
        out[1] >= {"A1"} and len(fb) == 1
    )  # gene 1 has no other P term: an F term goes, counted
    assert out[2] == full[2]


def test_without_references_and_rq2_graphs():
    flagged = [{"T1": [("IDA", "PMID:1", False), ("IMP", "PMID:9", False)], "T2": [("IDA", "PMID:9", True)]},
               {"T3": [("IMP", "PMID:2", True)], "T4": [("IMP", "PMID:3", False)]}]  # fmt: skip
    f = s2.without_references(flagged, {"PMID:9"})
    assert f == [{"T1": [("IDA", "PMID:1", False)]}, flagged[1]]
    g = s2.rq2_graphs(flagged)
    assert g["base"] == [{"T1", "T2"}, {"T3", "T4"}] and g["early"] == [{"T1"}, {"T4"}]
    assert g["real"] == {"PMID:9": [(0, "T2")], "PMID:2": [(1, "T3")]}
    assert s2.early_without_phenotype(flagged) == [{"T1"}, set()]


def test_ancestors_and_propagation():
    obo = ["[Term]", "id: GO:1", "alt_id: GO:9", "[Term]", "id: GO:2", "is_a: GO:1 ! one", "[Term]", "id: GO:3",
           "is_a: GO:2 ! two", "relationship: part_of GO:4 ! four", "relationship: regulates GO:5", "[Term]", "id: GO:4",
           "[Typedef]", "id: part_of"]  # fmt: skip
    parents, alt = s2.read_ancestors(obo)
    assert parents["GO:3"] == {"GO:2", "GO:4"} and alt == {"GO:9": "GO:1"}
    assert s2.propagate([{"GO:3"}, {"GO:9"}, set(), {"GO:7"}], parents, alt) == [
        {"GO:1", "GO:2", "GO:3", "GO:4"}, {"GO:1"}, set(), {"GO:7"}]  # fmt: skip


def test_thin_sets_touches_only_the_held_out_genes():
    sets = [{"a", "b", "c"}, {"a", "b", "c", "d"}, {"x"}]
    out = s2.thin_sets(sets, [1, 2], 2, np.random.default_rng(1))
    assert (
        out[0] is sets[0] and len(out[1]) == 2 and out[1] <= sets[1] and out[2] == {"x"}
    )


def test_complex_units_take_the_largest_complex():
    comp = [{"A", "B"}, {"B", "C", "D"}, {"E", "F"}]
    u = s2.complex_units(["A", "B", "C", "E", "Z", "Y"], comp)
    assert u[1] == u[2] and u[0] != u[1] and len(set(u.tolist())) == 5


def test_neighbour_average_skill_and_benefit_match_the_primary():
    sets, y, keep, folds = world()
    s = pv.similarity(sets)
    sk = s2.skill_with(s2.predictor("na", s, y), y, keep, folds, metrics=True)
    assert np.allclose(sk["pspec"], pv.skill(s, y, keep, folds, TOP_K, MIN_J))
    perms = [np.random.default_rng(i).permutation(len(y)) for i in range(3)]
    b = s2.benefit_with("na", s, y, keep, folds, perms)["pspec"]
    assert np.allclose(b, pv.benefit(s, y, keep, folds, perms, TOP_K, MIN_J))
    tb, _ = s2.thinned_benefit(sets, y, keep, folds, perms, 99, MIN_J, (1,))
    assert np.allclose(tb, b)  # nothing to thin: the benefit itself
    fb = s2.fallback(s, folds, MIN_J)
    mean_pred = sk["pspec"] == 0
    assert (
        fb <= mean_pred
    ).all()  # a gene that falls back predicts the mean, so scores 0


def test_metrics_know_a_perfect_and_a_constant_prediction():
    rng = np.random.default_rng(3)
    y, mu = rng.normal(size=(6, 40)), rng.normal(size=40)
    keep = np.ones((6, 40), bool)
    m = s2.metrics_of(y.copy(), mu, y, keep)
    assert (
        np.allclose(m["pspec"], 1)
        and np.allclose(m["top20"], 1)
        and np.allclose(m["retrieval"], 1)
    )
    assert np.allclose(m["component_removed"], 1)
    c = s2.metrics_of(np.tile(mu, (6, 1)), mu, y, keep)
    assert np.allclose(c["pspec"], 0) and np.allclose(c["retrieval"], 0.5)


def test_leave_one_out_errors_match_brute_force():
    rng = np.random.default_rng(5)
    X = rng.normal(size=(15, 3))
    Y = rng.normal(size=(15, 4))
    K = np.exp(-((X[:, None] - X[None]) ** 2).sum(-1))

    def brute(fit):
        return sum(
            ((Y[i] - fit(np.delete(np.arange(15), i), i)) ** 2).sum() for i in range(15)
        )

    for lam in (0.1, 10.0):
        kr = brute(
            lambda tr, i, lam=lam: K[i, tr]
            @ np.linalg.solve(K[np.ix_(tr, tr)] + lam * np.eye(14), Y[tr])
        )
        best, d, V = s2.loo_kernel_ridge(K, Y, (lam,))
        f = d / (d + lam)
        h, r = (V**2) @ f, Y - V @ (f[:, None] * (V.T @ Y))
        assert np.isclose(kr, ((r**2).sum(1) / (1 - h) ** 2).sum())
        rr = brute(
            lambda tr, i, lam=lam: X[i]
            @ np.linalg.solve(X[tr].T @ X[tr] + lam * np.eye(3), X[tr].T @ Y[tr])
        )
        assert np.isclose(rr, s2.loo_ridge(X, Y, (lam,))[1])
    assert s2.loo_ridge(X, Y)[0] in s2.LAMBDAS


def test_kernel_ridge_and_embedding_predict_with_the_right_shapes():
    sets, y, keep, folds = world(n=40)
    s = pv.similarity(sets)
    for kind, prior in (("kr", s), ("p2", s2.embedding(s, dims=8))):
        sk = s2.skill_with(s2.predictor(kind, prior, y), y, keep, folds)["pspec"]
        assert sk.shape == (40,) and np.isfinite(sk).all()


def test_weighted_pool_with_equal_weights_is_the_primary_pool():
    rng = np.random.default_rng(2)
    ds = [rng.normal(size=10), rng.normal(size=7)]
    labs = [rng.integers(0, 5, 10), rng.integers(3, 9, 7)]
    est, boot = s2.pooled_weighted(ds, [np.ones(10), np.ones(7)], labs, cf.B)
    e2, b2 = cf.pooled(ds, labs)
    assert np.isclose(est, e2) and np.allclose(boot, b2)


def test_every_item_runs_on_a_synthetic_world(tmp_path, monkeypatch):
    for k in ("REPEATS_RQ1", "REPEATS", "N_MATCHED", "N_NULL", "N_PLACEBOS", "PLACEBO_DRAWS", "PLACEBO_NULL", "B", "derive"):  # fmt: skip
        monkeypatch.setattr(cf, k, getattr(cf, k))
    monkeypatch.setattr(s2, "CFG", dict(s2.CFG))
    ctx = s2.synthetic_context()
    s2.run(ctx, list(s2.ITEMS), tmp_path)
    assert not list(tmp_path.glob("*.error.txt"))
    out = {i: json.loads((tmp_path / f"{i}.json").read_text()) for i in s2.ITEMS}
    assert not any(o["cut"] for o in out.values())
    assert out["from_primary"]["check_against_primary"]["all_match"]
    assert set(out["metrics"]) >= {"pspec", "top20", "component_removed", "retrieval"}
    assert (
        out["rq5"]["standard"]["mean"]["estimate"] == 0
    )  # the mean predictor's pspec_r is 0
