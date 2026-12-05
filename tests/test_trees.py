import math

import numpy as np
import pytest

from repliclade.util.evol_tree import (
    MAX_DISTANCE,
    build_tree,
    distance_matrix,
    pairwise_distance,
)
from repliclade.util.evolve import JukesCantor, _LUT

from test_tools import simulated_records


def codes(seq):
    return _LUT[np.frombuffer(seq.encode(), np.uint8)]


def splits(tree):
    """Set of non-trivial bipartitions of the tree's leaves (unrooted)."""
    leaves = sorted(c.name for c in tree.get_terminals())
    ref, out = leaves[0], set()
    for clade in tree.get_nonterminals():
        side = frozenset(c.name for c in clade.get_terminals())
        if 1 < len(side) < len(leaves) - 1:
            out.add(side if ref not in side else frozenset(leaves) - side)
    return out


# -------------------------------------------------------------- distances


def test_identity_jc_k2p_hand_computed():
    base = "ACGT" * 25  # 100 sites
    seq = list(base)
    # 10 transitions (A<->G at first ten A/G sites) and 10 transversions (A->C)
    ag = [i for i, c in enumerate(base) if c in "AG"][:10]
    for i in ag:
        seq[i] = "G" if base[i] == "A" else "A"
    cs = [i for i, c in enumerate(base) if c == "C"][:10]  # C -> A is a transversion
    for i in cs:
        seq[i] = "A"
    other = codes("".join(seq))
    ref = codes(base)
    p, ts, tv = 0.2, 0.1, 0.1
    assert pairwise_distance(ref, other, "identity") == pytest.approx(p)
    # JC69: -3/4 ln(1 - 4p/3)   (the legacy code used 1.25 instead of 4/3)
    assert pairwise_distance(ref, other, "jc69") == pytest.approx(
        -0.75 * math.log(1 - 4 * p / 3)
    )
    # K2P: -1/2 ln(1 - 2P - Q) - 1/4 ln(1 - 2Q)
    assert pairwise_distance(ref, other, "k2p") == pytest.approx(
        -0.5 * math.log(1 - 2 * ts - tv) - 0.25 * math.log(1 - 2 * tv)
    )


def test_gaps_are_ignored_pairwise_and_saturation_is_capped():
    a, b = codes("ACGT--"), codes("ACGA-C")
    assert pairwise_distance(a, b, "identity") == pytest.approx(0.25)
    assert pairwise_distance(codes("--"), codes("AC"), "jc69") == MAX_DISTANCE
    sat_a, sat_b = codes("ACGT" * 5), codes("CATG" * 5)  # p = 1 > 3/4
    assert pairwise_distance(sat_a, sat_b, "jc69") == MAX_DISTANCE
    assert pairwise_distance(sat_a, sat_b, "k2p") == MAX_DISTANCE


def test_jc_distance_recovers_true_divergence_identity_does_not():
    rng = np.random.default_rng(5)
    seq = "".join(rng.choice(list("ACGT"), size=30000))
    mu, t = 1e-3, 300  # 0.3 substitutions per site
    evolved = JukesCantor(mu, rng=6).evolve(seq, dt=t)
    ident = pairwise_distance(codes(seq), codes(evolved), "identity")
    jc = pairwise_distance(codes(seq), codes(evolved), "jc69")
    assert jc == pytest.approx(mu * t, abs=0.01)
    assert ident < 0.9 * mu * t  # uncorrected distance underestimates


def test_distance_matrix_shape_and_symmetry():
    recs = [("a", "ACGTAC"), ("b", "ACGTAA"), ("c", "TCGTAA")]
    dm = distance_matrix(recs, "jc69")
    assert dm.names == ["a", "b", "c"]
    assert dm["a", "b"] == dm["b", "a"] > 0
    assert dm["a", "a"] == 0
    with pytest.raises(ValueError):
        pairwise_distance(codes("AC"), codes("AG"), "nonsense")


# ------------------------------------------------------------ build_tree


@pytest.mark.parametrize("seed", [1, 2, 3])
@pytest.mark.parametrize(
    "method,kwargs",
    [
        ("nj", {"distance": "jc69"}),
        ("upgma", {"distance": "jc69"}),
        ("parsimony", {}),
    ],
)
def test_methods_recover_a_simulated_topology(method, kwargs, seed):
    result, records = simulated_records(6, seed=seed, length=4000)
    truth = result.extant_gene_tree
    for leaf in truth.get_terminals():
        leaf.name = f"gene {leaf.name}|long:name"
    tree = build_tree(records, method=method, **kwargs)
    assert sorted(c.name for c in tree.get_terminals()) == sorted(n for n, _ in records)
    assert splits(tree) == splits(truth)


def test_ml_recovers_a_simulated_topology(real_phyml):
    result, records = simulated_records(6, seed=1, length=4000)
    truth = result.extant_gene_tree
    for leaf in truth.get_terminals():
        leaf.name = f"gene {leaf.name}|long:name"
    assert splits(build_tree(records, method="ml")) == splits(truth)


def test_build_tree_validation():
    recs = [("a", "ACGT"), ("b", "ACGA"), ("c", "ACCA")]
    with pytest.raises(ValueError):
        build_tree(recs, method="nope")
    with pytest.raises(ValueError):
        build_tree(recs[:2])
    with pytest.raises(ValueError):
        build_tree(recs + [("a", "AAAA")])
    with pytest.raises(ValueError):
        build_tree([("a", "ACGT"), ("b", "ACG"), ("c", "ACGT")])
    with pytest.raises(ValueError):
        build_tree(recs, distance="nope")
