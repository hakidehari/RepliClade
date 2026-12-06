import math

import numpy as np
import pytest

from repliclade.util.evolve import (
    BASES,
    DEFAULT_KAPPA,
    Felsenstein,
    HKY85,
    JukesCantor,
    Kimura,
    base_frequencies,
    make_model,
)

N = 20000  # sites; keeps sampling error around 0.3 percentage points


def random_seq(n, seed=0, freqs=(0.25, 0.25, 0.25, 0.25)):
    # Distinct stream from any model rng seeded with the same small integer;
    # sharing a stream would correlate base choice with mutation draws.
    rng = np.random.default_rng([12345, seed])
    return "".join(rng.choice(list(BASES), size=n, p=freqs))


def divergence(a, b):
    return sum(x != y for x, y in zip(a, b)) / len(a)


def all_models(seq, mu=1e-3, rng=0):
    return [
        JukesCantor(mu, rng=rng),
        Kimura(mu, rng=rng),
        Felsenstein(seq, mu, rng=rng),
        HKY85(seq, mu, rng=rng),
    ]


# ------------------------------------------------------ matrix properties


@pytest.mark.parametrize("dt", [0.0, 1.0, 17.0, 1e4])
def test_transition_matrix_is_stochastic(dt):
    seq = random_seq(500, freqs=(0.1, 0.2, 0.3, 0.4))
    for m in all_models(seq, mu=5e-3):
        p = m.transition_matrix(dt)
        assert p.shape == (4, 4)
        assert (p >= 0).all()
        assert p.sum(axis=1) == pytest.approx(1.0)


def test_zero_time_is_identity():
    seq = random_seq(500, freqs=(0.1, 0.2, 0.3, 0.4))
    for m in all_models(seq):
        assert m.transition_matrix(0.0) == pytest.approx(np.eye(4))


def test_chapman_kolmogorov():
    seq = random_seq(500, freqs=(0.1, 0.2, 0.3, 0.4))
    for m in all_models(seq, mu=5e-3):
        assert m.transition_matrix(30) @ m.transition_matrix(70) == pytest.approx(
            m.transition_matrix(100)
        )


def test_stationary_distribution_and_detailed_balance():
    seq = random_seq(2000, freqs=(0.1, 0.2, 0.3, 0.4))
    for m in all_models(seq, mu=5e-3):
        p = m.transition_matrix(25)
        assert m.freqs @ p == pytest.approx(m.freqs)
        flux = m.freqs[:, None] * p
        assert flux == pytest.approx(flux.T)


def test_rate_matrix_normalised_to_mu():
    seq = random_seq(2000, freqs=(0.1, 0.2, 0.3, 0.4))
    for m in all_models(seq, mu=2e-3):
        q = m.rate_matrix
        assert -(m.freqs * np.diag(q)).sum() == pytest.approx(2e-3)
        assert q.sum(axis=1) == pytest.approx(0, abs=1e-15)


def test_jc_matches_closed_form():
    mu, t = 4e-3, 120
    p = JukesCantor(mu).transition_matrix(t)
    same = 0.25 + 0.75 * math.exp(-4 * mu * t / 3)
    diff = 0.25 - 0.25 * math.exp(-4 * mu * t / 3)
    assert p[0, 0] == pytest.approx(same)
    assert p[0, 1] == pytest.approx(diff)


def test_k80_matches_closed_form():
    # Kimura (1980): with transition rate a and each transversion rate b,
    #   P_ts = 1/4 + 1/4 e^{-4bt} - 1/2 e^{-2(a+b)t}
    #   P_tv = 1/4 - 1/4 e^{-4bt}      (per transversion target)
    mu, kappa, t = 4e-3, 3.0, 80
    b = mu / (kappa + 2) / 1.0  # total rate = a + 2b = (kappa + 2) b
    a = kappa * b
    p = Kimura(mu, kappa=kappa).transition_matrix(t)
    p_ts = 0.25 + 0.25 * math.exp(-4 * b * t) - 0.5 * math.exp(-2 * (a + b) * t)
    p_tv = 0.25 - 0.25 * math.exp(-4 * b * t)
    A, C, G, T = range(4)
    assert p[A, G] == pytest.approx(p_ts)
    assert p[C, T] == pytest.approx(p_ts)
    assert p[A, C] == pytest.approx(p_tv)
    assert p[A, T] == pytest.approx(p_tv)
    assert p[A, A] == pytest.approx(1 - p_ts - 2 * p_tv)


def test_hky_reduces_to_simpler_models():
    seq = random_seq(2000, freqs=(0.1, 0.2, 0.3, 0.4))
    mu = 3e-3
    assert HKY85(seq, mu, kappa=1.0).transition_matrix(50) == pytest.approx(
        Felsenstein(seq, mu).transition_matrix(50)
    )
    uniform = "ACGT" * 100
    assert HKY85(uniform, mu, kappa=2.0).transition_matrix(50) == pytest.approx(
        Kimura(mu, kappa=2.0).transition_matrix(50)
    )
    assert Felsenstein(uniform, mu).transition_matrix(50) == pytest.approx(
        JukesCantor(mu).transition_matrix(50)
    )


# ------------------------------------------------------------- simulation


def test_time_homogeneous_rate():
    """Regression: the old models double-counted time (rate grew with t)."""
    model = JukesCantor(1e-3, rng=3)
    seq = random_seq(N)
    early, late = [], []
    for gen in range(1, 1051):
        new = model.evolve(seq)
        if gen <= 50:
            early.append(divergence(seq, new))
        if gen > 1000:
            late.append(divergence(seq, new))
        seq = new
    early, late = np.mean(early), np.mean(late)
    assert early == pytest.approx(1e-3, rel=0.15)
    assert late == pytest.approx(1e-3, rel=0.15)


def test_single_step_equals_many_small_steps():
    seq = random_seq(N, seed=1)
    mu, t = 4e-3, 100
    expected = 0.75 * (1 - math.exp(-4 * mu * t / 3))

    one_jump = JukesCantor(mu, rng=1).evolve(seq, dt=t)
    stepped = seq
    m = JukesCantor(mu, rng=2)
    for _ in range(t):
        stepped = m.evolve(stepped)

    assert divergence(seq, one_jump) == pytest.approx(expected, abs=0.015)
    assert divergence(seq, stepped) == pytest.approx(expected, abs=0.015)


def test_kimura_transition_transversion_ratio():
    seq = random_seq(200000, seed=2)
    kappa = 4.0
    out = Kimura(1e-2, kappa=kappa, rng=2).evolve(seq)
    ts = tv = 0
    pairs = {("A", "G"), ("G", "A"), ("C", "T"), ("T", "C")}
    for a, b in zip(seq, out):
        if a != b:
            if (a, b) in pairs:
                ts += 1
            else:
                tv += 1
    # one transition target vs two transversion targets -> ts/tv ~ kappa / 2
    assert ts / tv == pytest.approx(kappa / 2, rel=0.08)


def test_long_run_converges_to_model_frequencies():
    target = (0.5, 0.1, 0.1, 0.3)
    biased = random_seq(5000, seed=4, freqs=target)
    model = HKY85(biased, 1e-3, rng=5)
    out = model.evolve("ACGT" * 5000, dt=10000)
    observed = [out.count(b) / len(out) for b in BASES]
    assert observed == pytest.approx(list(model.freqs), abs=0.015)
    assert list(model.freqs) == pytest.approx(target, abs=0.03)


def test_non_acgt_characters_pass_through():
    seq = "AC-GTNNRY" * 200
    for m in all_models(seq, mu=0.2):
        out = m.evolve(seq, dt=50)
        assert len(out) == len(seq)
        for i, ch in enumerate(seq):
            if ch not in BASES:
                assert out[i] == ch
        assert out != seq  # but the real bases did change


def test_edge_cases():
    m = JukesCantor(1e-2, rng=0)
    assert m.evolve("") == ""
    assert m.evolve("---NNN") == "---NNN"
    assert JukesCantor(0.0, rng=0).evolve("ACGT" * 10, dt=1e6) == "ACGT" * 10
    assert m.evolve("ACGT", dt=0) == "ACGT"


def test_reproducible_with_seed_and_independent_models_differ():
    seq = random_seq(2000)
    a = HKY85(seq, 1e-2, rng=42).evolve(seq, dt=20)
    b = HKY85(seq, 1e-2, rng=42).evolve(seq, dt=20)
    c = HKY85(seq, 1e-2, rng=43).evolve(seq, dt=20)
    assert a == b
    assert a != c


def test_one_model_instance_can_be_shared_between_lineages():
    """No per-lineage state: evolving B must not change how A evolves."""
    seq = random_seq(200000, seed=6)
    m = JukesCantor(2e-3, rng=7)
    for _ in range(20):
        m.evolve(seq)  # another lineage using the same model object
    assert divergence(seq, m.evolve(seq)) == pytest.approx(2e-3, rel=0.15)


# ---------------------------------------------------------------- helpers


def test_base_frequencies():
    assert base_frequencies("AACG-NT") == pytest.approx([2 / 5, 1 / 5, 1 / 5, 1 / 5])
    assert base_frequencies("") == pytest.approx([0.25] * 4)
    assert base_frequencies("---") == pytest.approx([0.25] * 4)
    f = base_frequencies("AAAACC")  # G and T absent -> add-one smoothing
    assert (f > 0).all() and f.sum() == pytest.approx(1.0)


def test_make_model_names_and_errors():
    assert isinstance(make_model("jukescantor", 1e-3), JukesCantor)
    assert isinstance(make_model("kimura", 1e-3), Kimura)
    assert isinstance(make_model("felsenstein", 1e-3, seq="ACGT"), Felsenstein)
    assert isinstance(make_model("hasegawa", 1e-3, seq="ACGT"), HKY85)
    assert isinstance(make_model("HKY85", 1e-3), HKY85)
    assert make_model("kimura", 1e-3).kappa == DEFAULT_KAPPA
    with pytest.raises(ValueError):
        make_model("nonsense", 1e-3)


def test_constructor_validation():
    with pytest.raises(ValueError):
        JukesCantor(-1)
    with pytest.raises(ValueError):
        Kimura(1e-3, kappa=0)


def test_indels_keep_length_arithmetic():
    m = JukesCantor(1e-3, rng=0)
    seq = "ACGT" * 50
    for _ in range(50):
        out = m.execute_indel(seq)
        assert len(out) - len(seq) in {3, 6, 9, -3, -6, -9}


@pytest.mark.parametrize("sparse", [True, False], ids=["sparse", "dense"])
def test_sampler_matches_transition_matrix(sparse):
    """Both sampling strategies must reproduce P(dt) exactly (in distribution)."""
    biased = random_seq(4000, seed=8, freqs=(0.4, 0.1, 0.2, 0.3))
    model = HKY85(biased, 3e-3, kappa=4.0, rng=11)
    model._SPARSE_EXPECTED_CHANGES = 10**9 if sparse else 0
    codes = np.tile(np.arange(4, dtype=np.uint8), 250)  # 1000 sites, 250 of each
    counts = np.zeros((4, 4))
    reps = 3000
    for _ in range(reps):
        new = model.evolve_codes(codes)
        np.add.at(counts, (codes, new), 1)
    expected = model.transition_matrix(1.0) * 250 * reps
    off_diag = ~np.eye(4, dtype=bool)
    # substitution counts are ~Poisson(expected): require every cell within 4 sigma
    z = (counts[off_diag] - expected[off_diag]) / np.sqrt(expected[off_diag])
    assert np.abs(z).max() < 4
    # and no systematic bias overall
    assert counts[off_diag].sum() == pytest.approx(expected[off_diag].sum(), rel=0.03)


def test_sparse_and_dense_agree_for_large_dt():
    seq = random_seq(N, seed=9)
    mu, t = 4e-3, 100
    expected = 0.75 * (1 - math.exp(-4 * mu * t / 3))
    m = JukesCantor(mu, rng=21)
    m._SPARSE_EXPECTED_CHANGES = 0
    assert divergence(seq, m.evolve(seq, dt=t)) == pytest.approx(expected, abs=0.015)


# -------------------------------------------------- rate variation (+Gamma, +I)

from repliclade.util.evolve import RateVariation, discrete_gamma_rates  # noqa: E402


def test_discrete_gamma_matches_yang_1994():
    # Yang (1994), mean method, alpha = 0.5, K = 4 categories
    assert discrete_gamma_rates(0.5, 4) == pytest.approx(
        [0.0334, 0.2519, 0.8203, 2.8944], abs=1e-3
    )


@pytest.mark.parametrize("alpha", [0.1, 0.5, 2.0, 50.0])
def test_discrete_gamma_has_mean_one_and_is_increasing(alpha):
    r = discrete_gamma_rates(alpha, 4)
    assert r.mean() == pytest.approx(1.0)
    assert (np.diff(r) > 0).all()


def test_large_alpha_approaches_no_variation():
    assert discrete_gamma_rates(1e4, 4) == pytest.approx(np.ones(4), abs=0.03)


def test_rate_variation_validation_and_means():
    with pytest.raises(ValueError):
        RateVariation(alpha=0)
    with pytest.raises(ValueError):
        RateVariation(pinvar=1.0)
    for rv in (RateVariation(0.5), RateVariation(0.5, 0.3), RateVariation(None, 0.4)):
        probs = rv.category_probabilities()
        assert probs.sum() == pytest.approx(1.0)
        assert (probs * rv.category_rates()).sum() == pytest.approx(1.0)
    rates = RateVariation(0.5, 0.3).draw(100000, rng=0)
    assert (rates == 0).mean() == pytest.approx(0.3, abs=0.01)
    assert rates.mean() == pytest.approx(1.0, abs=0.02)


def test_invariant_sites_never_change():
    seq = random_seq(4000, seed=20)
    rates = RateVariation(alpha=None, pinvar=0.5).draw(len(seq), rng=1)
    out = JukesCantor(1e-2, rng=2, site_rates=rates).evolve(seq, dt=500)
    invariant = rates == 0
    assert invariant.sum() > 1500
    assert all(a == b for a, b, inv in zip(seq, out, invariant) if inv)
    assert any(a != b for a, b, inv in zip(seq, out, invariant) if not inv)


def test_overall_divergence_matches_gamma_mixture_expectation():
    """Mean rate stays mu, but divergence is the average over rate classes."""
    mu, t, alpha, pinv = 4e-3, 100, 0.5, 0.2
    rv = RateVariation(alpha, pinv)
    n = 60000
    seq = random_seq(n, seed=21)
    rates = rv.draw(n, rng=3)
    out = JukesCantor(mu, rng=4, site_rates=rates).evolve(seq, dt=t)
    expected = sum(
        p * 0.75 * (1 - math.exp(-4 * mu * t * r / 3))
        for p, r in zip(rv.category_probabilities(), rv.category_rates())
    )
    homogeneous = 0.75 * (1 - math.exp(-4 * mu * t / 3))
    assert divergence(seq, out) == pytest.approx(expected, abs=0.01)
    assert expected < homogeneous  # saturation makes variable-rate data look younger


def test_site_rate_length_must_match_sequence():
    m = JukesCantor(1e-3, rng=0, site_rates=np.ones(10))
    with pytest.raises(ValueError):
        m.evolve("ACGT")
    with pytest.raises(ValueError):
        JukesCantor(1e-3, site_rates=[-1.0, 1.0])


def test_all_invariant_model_changes_nothing():
    m = JukesCantor(1e-1, rng=0, site_rates=np.zeros(8))
    assert m.evolve("ACGTACGT", dt=1e4) == "ACGTACGT"
