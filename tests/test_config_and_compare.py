from io import StringIO

import pytest
from Bio import Phylo

from repliclade.sim.config import ConfigAnswers, PipelineConfig
from repliclade.util.treecompare import robinson_foulds, splits


def tree(newick):
    return Phylo.read(StringIO(newick), "newick")


# ------------------------------------------------------------------ config


def test_config_defaults_and_answers():
    c = PipelineConfig(input="x.fasta")
    a = ConfigAnswers(c)
    assert a.input_file() == "x.fasta"
    assert a.rate_variation() == (0.5, 0.0)
    assert a.event_rates(1e-5, 100) == (1.0, 1.0)
    assert a.generations(1234.6) == 1235
    assert a.kappa() == 3.0 and a.tree_distance() == "jc69"


def test_config_run_length_options():
    assert ConfigAnswers(PipelineConfig("x", generations=77)).generations(5) == 77
    c = PipelineConfig("x", years=2e6, years_per_generation=10)
    assert ConfigAnswers(c).generations(5) == 200000


@pytest.mark.parametrize(
    "kwargs",
    [
        {"theta_method": "bogus"},
        {"model": "gtr"},
        {"coalescent_model": "gtr"},
        {"tree_method": "bogus"},
        {"tree_distance": "bogus"},
        {"mu": 0},
        {"rho_dup": -1},
        {"min_extant": 0},
        {"generations": 0},
        {"years": 5.0},
        {"years_per_generation": 5.0},
        {"generations": 10, "years": 5.0, "years_per_generation": 1.0},
        {"years": -1.0, "years_per_generation": 1.0},
    ],
)
def test_config_rejects_bad_values(kwargs):
    with pytest.raises(ValueError):
        PipelineConfig(input="x", **kwargs)


# ------------------------------------------------------------ tree compare


def test_identical_trees_including_rooted_vs_unrooted():
    rooted = tree("(((a:1,b:1):1,c:1):1,(d:1,e:1):1);")
    unrooted = tree("((a:1,b:1):1,c:1,(d:1,e:1):1);")
    result = robinson_foulds(unrooted, rooted)
    assert result.distance == 0 and result.identical
    assert result.normalized == 0 and result.recovered == 1 and result.n_true == 2


def test_hand_computed_distance():
    true = tree("(((a,b),c),(d,(e,f)));")  # splits ab|cdef? ab, abc, ef
    other = tree("(((a,c),b),(d,(e,f)));")  # ac, abc, ef
    t, o = splits(true), splits(other)
    assert len(t) == 3 and len(o) == 3 and len(t & o) == 2
    r = robinson_foulds(other, true)
    assert (r.distance, r.shared, r.n_true, r.n_inferred) == (2, 2, 3, 3)
    assert r.normalized == pytest.approx(2 / 6)
    assert r.recovered == pytest.approx(2 / 3)


def test_completely_different_and_star_trees():
    a = tree("(((a,b),c),((d,e),f));")
    b = tree("(((a,d),e),((b,c),f));")
    assert robinson_foulds(a, b).shared == 0
    star = tree("(a,b,c,d,e,f);")
    r = robinson_foulds(star, a)
    assert r.n_inferred == 0 and r.distance == r.n_true and r.recovered == 0
    assert robinson_foulds(star, star).normalized == 0.0  # nothing to disagree about


def test_small_trees_and_mismatched_leaves():
    three = tree("(a,b,c);")
    assert robinson_foulds(three, three).recovered == 1.0
    with pytest.raises(ValueError, match="different leaves"):
        robinson_foulds(tree("((a,b),(c,d));"), tree("((a,b),(c,e));"))
    with pytest.raises(ValueError, match="unique"):
        splits(tree("((a,a),(b,c));"))
