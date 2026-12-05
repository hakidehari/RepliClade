import time

import numpy as np
import pytest

from repliclade.util.motifs import Motif, MotifFinder

MOTIF = "ACGTTGCA"


def planted(n, length, seed, mutations=0, motif=MOTIF):
    """n random sequences, each with `motif` planted (with up to `mutations` changes)."""
    rng = np.random.default_rng([99, seed])
    seqs, starts = [], []
    for _ in range(n):
        s = list("".join(rng.choice(list("ACGT"), size=length)))
        window = list(motif)
        for pos in rng.choice(len(motif), size=mutations, replace=False):
            window[pos] = rng.choice([c for c in "ACGT" if c != window[pos]])
        start = int(rng.integers(0, length - len(motif) + 1))
        s[start : start + len(motif)] = window
        seqs.append("".join(s))
        starts.append(start)
    return seqs, starts


# -------------------------------------------------------------------- Motif


def test_counts_pwm_consensus_and_score():
    m = Motif(["ACGT", "ACGA", "TCGA"])
    assert m.alphabet == ["A", "C", "G", "T"]
    assert m.counts.tolist() == [[2, 0, 0, 2], [0, 3, 0, 0], [0, 0, 3, 0], [1, 0, 0, 1]]
    assert m.consensus() == "ACGA"
    assert m.score() == 2 + 3 + 3 + 2
    assert m.pwm.sum(axis=0) == pytest.approx(1.0)
    assert m.probability("ACGA") == pytest.approx((2 / 3) * 1 * 1 * (2 / 3))
    assert m.probability("TTTT") == 0.0 and m.probability("ACGN") == 0.0


def test_masked_consensus_regression():
    """The legacy implementation raised TypeError (len(self.seqs / 2))."""
    m = Motif(["ACGT", "ACGA", "TCGA", "TTAA"])
    assert m.masked_consensus() == "-CGA"  # column 0 is a 2-2 tie
    assert m.masked_consensus(mask="N") == "NCGA"


def test_pseudocount_removes_zero_probabilities():
    m = Motif(["AA", "AA"], alphabet="ACGT", pseudocount=0.5)
    assert m.probability("AC") > 0
    assert m.pwm.sum(axis=0) == pytest.approx(1.0)


def test_window_probabilities_cover_every_position():
    """Regression: the legacy version scored the same window at every position."""
    m = Motif(["ACG", "ACG"], alphabet="ACGT", pseudocount=0.1)
    probs = m.window_probabilities("TTACGTT")
    assert probs.size == 5  # len - width + 1 windows, including the last
    assert int(probs.argmax()) == 2 and m.most_probable_position("TTACGTT") == 2
    assert m.most_probable_position("TTTACG") == 3  # motif at the very end is found
    with pytest.raises(ValueError):
        m.window_probabilities("AC")


def test_motif_validation():
    with pytest.raises(ValueError):
        Motif([])
    with pytest.raises(ValueError):
        Motif(["AC", "ACG"])
    with pytest.raises(ValueError):
        Motif(["AC"], pseudocount=-1)


# ------------------------------------------------------------- MotifFinder


def test_finder_validation():
    with pytest.raises(ValueError):
        MotifFinder([], 3)
    with pytest.raises(ValueError):
        MotifFinder(["ACGT"], 0)
    with pytest.raises(ValueError):
        MotifFinder(["ACGT", "AC"], 3)


def test_score_of_hand_picked_positions():
    f = MotifFinder(["TTACGT", "ACGTTT", "TTTACG"], 3)
    assert f.score([2, 0, 3]) == 9  # ACG, ACG, ACG
    assert f.score([0, 0, 0]) < 9
    assert f.score([2, 0]) == 6  # partial choices score their prefix


def test_alphabet_comes_from_all_sequences():
    """Regression: the legacy alphabet was taken from the first sequence only."""
    f = MotifFinder(["AAAA", "CCCC", "GGTT"], 2)
    assert f.alphabet == ["A", "C", "G", "T"]
    assert f.exhaustive_search().score >= 2


def test_exact_algorithms_find_the_planted_motif_and_agree():
    seqs, starts = planted(4, 14, seed=1, motif="ACGTTG")
    f = MotifFinder(seqs, 6)
    exhaustive, bnb = f.exhaustive_search(), f.branch_and_bound()
    assert exhaustive.score == bnb.score == 4 * 6
    assert exhaustive.positions == bnb.positions == starts
    assert exhaustive.motif.consensus() == "ACGTTG"


def test_branch_and_bound_matches_exhaustive_on_noisy_data():
    for seed in range(5):
        seqs, _ = planted(4, 12, seed=seed, mutations=2, motif="ACGTTG")
        f = MotifFinder(seqs, 5)
        a, b = f.exhaustive_search(), f.branch_and_bound()
        assert (a.score, a.positions) == (b.score, b.positions)


def test_branch_and_bound_prunes():
    seqs, starts = planted(7, 22, seed=3)
    f = MotifFinder(seqs, 8)
    start = time.perf_counter()
    result = f.branch_and_bound()  # exhaustive search would visit 15**7 = 1.7e8 combinations
    assert time.perf_counter() - start < 20
    assert result.score == 7 * 8 and result.positions == starts


@pytest.mark.parametrize("algorithm", ["greedy_consensus", "stochastic", "gibbs"])
@pytest.mark.parametrize("seed", [0, 1, 2])
def test_heuristics_find_a_strong_planted_motif(algorithm, seed):
    # (8, 1) planted motif in 12 sequences of length 60: easy for every method
    seqs, starts = planted(12, 60, seed=seed, mutations=1)
    f = MotifFinder(seqs, 8, rng=seed)
    result = getattr(f, algorithm)()
    # random windows can occasionally outscore the planted ones, so compare scores
    assert result.score >= f.motif(starts).score()
    assert result.score == f.score(result.positions)
    assert result.motif.consensus() == MOTIF


def test_beam_search_beats_plain_greedy():
    """CONSENSUS keeps many partial solutions; one is easily fooled by chance matches."""
    wins = 0
    for seed in range(10):
        seqs, starts = planted(12, 60, seed=seed, mutations=1)
        f = MotifFinder(seqs, 8)
        wins += f.greedy_consensus(beam_width=100).score >= f.motif(starts).score()
        assert f.greedy_consensus(beam_width=100).score >= f.greedy_consensus(beam_width=1).score
    assert wins >= 9


@pytest.mark.parametrize("algorithm", ["stochastic", "gibbs"])
def test_randomised_heuristics_are_reproducible(algorithm):
    seqs, _ = planted(8, 40, seed=4, mutations=2)
    runs = [getattr(MotifFinder(seqs, 8, rng=11), algorithm)().positions for _ in range(2)]
    assert runs[0] == runs[1]


def test_heuristics_never_beat_the_exact_optimum():
    seqs, _ = planted(4, 14, seed=7, mutations=3, motif="ACGTTG")
    f = MotifFinder(seqs, 6, rng=3)
    best = f.branch_and_bound().score
    for result in (f.greedy_consensus(), f.stochastic(), f.gibbs(iterations=100)):
        assert result.score <= best
        assert result.score == f.score(result.positions)


def test_motif_at_sequence_edges_is_reachable():
    """Regression: the legacy window loops stopped one window short."""
    seqs = ["ACGTAAAA", "AAAAACGT", "AAAAAAAA"[:0] + "TACGTAAA"]
    f = MotifFinder(seqs, 4, rng=0)
    assert f.exhaustive_search().positions == [0, 4, 1]
    assert f.greedy_consensus().positions == [0, 4, 1]


def test_single_sequence_edge_cases():
    f = MotifFinder(["ACGT"], 2, rng=0)
    assert f.exhaustive_search().score == 2
    assert f.greedy_consensus().positions == [0]
    assert f.gibbs().positions == [0]
