import math

import numpy as np
import pytest

from repliclade.sim.ancestor import (
    _sample_parent,
    count_segregating_sites,
    estimate_population,
    fay_wu_theta_h_per_site,
    infer_ancestor,
    watterson_theta_per_site,
)
from repliclade.util.evolve import JukesCantor, _LUT

SEQS = ["AAA", "AAA", "ACA", "ACC"]


def codes(seq):
    return _LUT[np.frombuffer(seq.encode(), np.uint8)]


def rand_seq(n, seed):
    rng = np.random.default_rng([777, seed])
    return "".join(rng.choice(list("ACGT"), size=n))


# -------------------------------------------------------------- estimators


def test_segregating_sites_definitions():
    assert count_segregating_sites(SEQS) == 2  # textbook: any variable column
    assert count_segregating_sites(SEQS, major_allele_cutoff=0.7) == 1  # legacy
    assert count_segregating_sites(["AAA"] * 4) == 0


def test_gap_and_ambiguous_columns_are_dropped():
    seqs = ["AA-A", "ACNA", "AAAA", "AAAC"]
    # columns 2 (gap, N) is dropped; col0 constant, col1 A/C/A/A variable, col3 A/A/A/C variable
    assert count_segregating_sites(seqs) == 2
    est = estimate_population(seqs, 1e-3)
    assert est.sites_used == 3


def test_watterson_theta_hand_computed():
    a_n = 1 + 1 / 2 + 1 / 3
    assert watterson_theta_per_site(SEQS) == pytest.approx(2 / a_n / 3)


def test_fay_wu_theta_h_hand_computed():
    # column1: derived C in 2 seqs -> 2^2 ; column2: derived C in 1 seq -> 1^2
    assert fay_wu_theta_h_per_site(SEQS) == pytest.approx((4 + 1) / 6 / 3)


@pytest.mark.parametrize("method", ["watterson", "faywu"])
def test_population_estimate_arithmetic(method):
    mu = 1e-4
    est = estimate_population(SEQS, mu, method=method)
    assert est.ne == pytest.approx(est.theta_per_site / (4 * mu))
    assert est.tmrca == pytest.approx(4 * est.ne * (1 - 1 / 4))  # Kingman E[T_MRCA]
    assert est.n_sequences == 4 and est.method == method


def test_theta_is_per_site_not_per_locus():
    """Regression: the legacy code paired a per-locus theta with a per-site mu,
    inflating Ne by the sequence length."""
    short = estimate_population(["AC", "AA", "AC", "AA"], 1e-4)
    # the same two columns padded with 98 constant ones: same S, 50x more sites
    long = estimate_population(["AC" + "G" * 98, "AA" + "G" * 98] * 2, 1e-4)
    assert long.theta_per_site == pytest.approx(short.theta_per_site / 50)


def test_estimator_validation():
    with pytest.raises(ValueError):
        estimate_population(SEQS, 1e-4, method="nope")
    with pytest.raises(ValueError):
        estimate_population(SEQS, 0.0)
    with pytest.raises(ValueError):
        estimate_population(["ACGT"], 1e-4)
    with pytest.raises(ValueError):
        estimate_population(["ACG", "AC"], 1e-4)  # not aligned
    with pytest.raises(ValueError):
        estimate_population(["A-", "-A"], 1e-4)  # nothing usable


# ------------------------------------------------------- posterior sampler


def test_parent_posterior_is_calibrated():
    """
    If the parent is sampled from its exact posterior given two children, the
    sampled parent is exchangeable with the true one: its divergence from a child
    must match the model's expected divergence over the same branch length.
    """
    mu, t, n = 4e-3, 80, 40000
    model = JukesCantor(mu, rng=1)
    parent = rand_seq(n, 1)
    a = model.evolve(parent, dt=t)
    b = model.evolve(parent, dt=t)
    sampled = _sample_parent(codes(a), codes(b), t, t, model, np.random.default_rng(5))
    sampled = "".join("ACGT"[c] for c in sampled)
    expected = 0.75 * (1 - math.exp(-4 * mu * t / 3))
    div = lambda x, y: sum(p != q for p, q in zip(x, y)) / n
    assert div(sampled, a) == pytest.approx(expected, abs=0.012)
    assert div(sampled, b) == pytest.approx(expected, abs=0.012)
    assert div(parent, a) == pytest.approx(expected, abs=0.012)
    # and it is better informed than a random guess: agreeing children win
    agree = [i for i in range(n) if a[i] == b[i]]
    assert np.mean([sampled[i] == a[i] for i in agree]) > 0.9


def test_parent_sampler_gap_handling():
    model = JukesCantor(1e-3, rng=2)
    a, b = codes("AC-A-"), codes("A-GA-")
    out = _sample_parent(a, b, 10, 10, model, np.random.default_rng(0))
    assert out[4] == 255  # gap in both stays a gap
    assert (out[[0, 1, 2, 3]] < 4).all()
    assert out[0] == 0 and out[3] == 0  # confident when children agree and t is small


def test_parent_sampler_zero_branch_length_picks_a_child():
    model = JukesCantor(1e-3, rng=3)
    a, b = codes("ACGT" * 100), codes("CATG" * 100)
    out = _sample_parent(a, b, 0.0, 0.0, model, np.random.default_rng(0))
    assert ((out == a) | (out == b)).all()


# ---------------------------------------------------------------- ancestor


def test_infer_ancestor_basic_properties():
    seqs = ["ACGTACGT", "ACGTACGA", "ACGAACGT", "TCGTACGT"]
    res = infer_ancestor(seqs, ne=500, mu=1e-3, rng=1)
    assert len(res.sequence) == 8 and set(res.sequence) <= set("ACGT")
    assert len(res.coalescence_times) == 3
    assert res.coalescence_times == sorted(res.coalescence_times)
    assert res.tmrca == res.coalescence_times[-1]


def test_infer_ancestor_reproducible():
    seqs = [rand_seq(200, 4), rand_seq(200, 5), rand_seq(200, 6)]
    a = infer_ancestor(seqs, 300, 1e-3, rng=9)
    b = infer_ancestor(seqs, 300, 1e-3, rng=9)
    c = infer_ancestor(seqs, 300, 1e-3, rng=10)
    assert (a.sequence, a.tmrca) == (b.sequence, b.tmrca)
    assert (a.sequence, a.tmrca) != (c.sequence, c.tmrca)


def test_identical_sequences_give_that_sequence():
    seq = rand_seq(300, 7)
    res = infer_ancestor([seq] * 4, ne=0.0, mu=1e-3, rng=0)
    assert res.sequence == seq and res.tmrca == 0.0


def test_ancestor_is_gap_free_and_drops_all_gap_columns():
    seqs = ["AC-GT", "AC-GA", "AC-AT"]
    res = infer_ancestor(seqs, ne=10, mu=1e-3, rng=0)
    assert "-" not in res.sequence
    assert len(res.sequence) == 4  # column 2 is a gap in every sequence


def test_mean_tmrca_matches_kingman():
    n, ne = 5, 1000
    seqs = [rand_seq(30, i) for i in range(n)]
    times = [infer_ancestor(seqs, ne, 1e-4, rng=s).tmrca for s in range(600)]
    assert np.mean(times) == pytest.approx(4 * ne * (1 - 1 / n), rel=0.1)


def test_close_sequences_give_a_close_ancestor():
    base = rand_seq(500, 11)
    model = JukesCantor(1e-3, rng=12)
    leaves = [model.evolve(base, dt=20) for _ in range(5)]
    # ne chosen so the expected TMRCA (4 ne (1 - 1/n) ~ 40 generations) matches
    res = infer_ancestor(leaves, ne=12, mu=1e-3, rng=3)
    d = sum(x != y for x, y in zip(base, res.sequence)) / 500
    assert d < 0.1


def test_infer_ancestor_validation():
    with pytest.raises(ValueError):
        infer_ancestor(["ACGT"], 10, 1e-3)
    with pytest.raises(ValueError):
        infer_ancestor(["ACGT", "ACG"], 10, 1e-3)
