import math
import time

import numpy as np
import pytest

from repliclade.sim.engine import (
    SimulationParams,
    SimulationTooLarge,
    simulate,
    simulate_conditioned,
)

ANCESTOR = "ACGT" * 50


def run(seed=0, **kw):
    kw.setdefault("generations", 1000)
    kw.setdefault("mu", 1e-3)
    kw.setdefault("model", "hasegawa")
    return simulate(ANCESTOR, SimulationParams(**kw), rng=seed)


def busy(seed):
    """A run with plenty of events: ~6 duplications per lineage."""
    return run(seed, generations=2000, mu=1e-3, rho_dup=3.0, rho_ext=2.5)


# ---------------------------------------------------------------- basics


def test_no_events_when_rates_are_zero():
    r = run(rho_dup=0, rho_ext=0)
    assert r.events == []
    assert len(r.lineages) == 1 and r.lineages[0].alive
    assert r.lineages[0].seq != ANCESTOR  # but it did mutate


def test_zero_generations_returns_ancestor():
    r = run(generations=0)
    assert [l.seq for l in r.lineages] == [ANCESTOR]


def test_reproducible_and_seed_sensitive():
    a, b, c = busy(5), busy(5), busy(6)
    assert [l.seq for l in a.lineages] == [l.seq for l in b.lineages]
    assert [e.time for e in a.events] == [e.time for e in b.events]
    assert [e.time for e in a.events] != [e.time for e in c.events]


def test_parameter_validation():
    with pytest.raises(ValueError):
        run(mu=-1)
    with pytest.raises(ValueError):
        run(rho_dup=-1)
    with pytest.raises(ValueError):
        run(generations=-5)


# ------------------------------------------------------------ invariants


@pytest.mark.parametrize("seed", range(8))
def test_structural_invariants(seed):
    r = busy(seed)
    horizon = r.params.generations
    ids = [l.id for l in r.lineages]
    assert ids == list(range(1, len(ids) + 1))

    by_id = {l.id: l for l in r.lineages}
    assert by_id[1].parent_id is None and by_id[1].birth_time == 0
    for l in r.lineages:
        assert len(l.seq) == len(ANCESTOR)
        assert l.synced_to <= horizon + 1e-9
        if l.parent_id is not None:
            assert l.parent_id < l.id
            assert l.birth_time >= by_id[l.parent_id].birth_time
        if not l.alive:
            assert l.birth_time <= l.death_time <= horizon

    times = [e.time for e in r.events]
    assert times == sorted(times)
    dups = [e for e in r.events if e.kind == "duplication"]
    exts = [e for e in r.events if e.kind == "extinction"]
    assert len(r.lineages) == 1 + len(dups)
    assert len(r.extant) == 1 + len(dups) - len(exts)
    assert len(r.extant) >= 1  # the last survivor is never lost
    assert {e.new_lineage for e in dups} == set(ids[1:])


def test_extinct_lineages_stop_evolving():
    r = busy(2)
    for l in r.extinct:
        assert l.synced_to == pytest.approx(l.death_time)


# ----------------------------------------------------------------- trees


@pytest.mark.parametrize("seed", range(6))
def test_gene_tree_is_a_correct_bifurcating_history(seed):
    r = busy(seed)
    tree = r.gene_tree
    leaves = tree.get_terminals()
    assert sorted(int(c.name) for c in leaves) == [l.id for l in r.lineages]
    n_dups = sum(e.kind == "duplication" for e in r.events)
    internal = tree.get_nonterminals()
    assert len(internal) == n_dups
    assert all(len(c.clades) == 2 for c in internal)

    by_id = {l.id: l for l in r.lineages}
    horizon = r.params.generations
    for leaf in leaves:
        lin = by_id[int(leaf.name)]
        end = horizon if lin.alive else lin.death_time
        # Biopython's distance() excludes the root's own (stem) branch
        stem = tree.root.branch_length
        assert stem + tree.distance(leaf) == pytest.approx(end)


def test_gene_tree_without_events_is_a_single_branch():
    r = run(rho_dup=0, rho_ext=0)
    assert [c.name for c in r.gene_tree.get_terminals()] == ["1"]
    assert r.gene_tree.root.branch_length == r.params.generations


def test_true_tree_nests_each_lineage_under_its_parent():
    r = busy(3)
    tree = r.true_tree
    assert tree.root.name == "1"
    names = [c.name for c in tree.find_clades()]
    assert sorted(map(int, names)) == [l.id for l in r.lineages]
    for l in r.lineages:
        if l.parent_id is not None:
            parent = next(tree.find_clades(name=str(l.parent_id)))
            assert str(l.id) in [c.name for c in parent.clades]


@pytest.mark.parametrize("seed", range(8))
def test_extant_gene_tree_is_the_pruned_history(seed):
    r = busy(seed)
    tree = r.extant_gene_tree
    horizon = r.params.generations
    leaves = tree.get_terminals()
    assert sorted(int(c.name) for c in leaves) == [l.id for l in r.extant]
    assert len(tree.get_nonterminals()) == max(len(leaves) - 1, 0)  # still binary
    assert all(len(c.clades) == 2 for c in tree.get_nonterminals())
    # survivors all end at the horizon, so the pruned tree is ultrametric
    for leaf in leaves:
        stem = tree.root.branch_length or 0.0
        assert stem + tree.distance(leaf) == pytest.approx(horizon)
    # pruning must not mutate the full tree
    assert len(r.gene_tree.get_terminals()) == len(r.lineages)


def test_pruned_tree_with_a_single_survivor():
    # extinction-heavy: find a run that ends with exactly one surviving lineage
    for seed in range(200):
        r = run(seed, generations=2000, mu=1e-3, rho_dup=1.0, rho_ext=20.0)
        if len(r.extant) == 1 and len(r.lineages) > 1:
            leaves = r.extant_gene_tree.get_terminals()
            assert [int(c.name) for c in leaves] == [r.extant[0].id]
            return
    pytest.fail("scenario never produced a single survivor")


# ------------------------------------------------------- conditioned runs


def test_simulate_conditioned_guarantees_min_extant():
    params = SimulationParams(generations=1500, mu=1e-3, rho_dup=1.0, rho_ext=1.0)
    attempts = []
    for seed in range(15):
        r = simulate_conditioned(ANCESTOR, params, seed, min_extant=3)
        assert len(r.extant) >= 3
        attempts.append(r.attempts)
    assert max(attempts) > 1  # rejection sampling really was needed


def test_simulate_conditioned_is_reproducible():
    params = SimulationParams(generations=1500, mu=1e-3, rho_dup=1.0, rho_ext=1.0)
    a = simulate_conditioned(ANCESTOR, params, 3, min_extant=3)
    b = simulate_conditioned(ANCESTOR, params, 3, min_extant=3)
    assert a.attempts == b.attempts
    assert [l.seq for l in a.lineages] == [l.seq for l in b.lineages]


def test_simulate_conditioned_gives_up():
    params = SimulationParams(generations=100, mu=1e-3, rho_dup=0.0, rho_ext=0.0)
    with pytest.raises(SimulationTooLarge):
        simulate_conditioned(ANCESTOR, params, 0, min_extant=2, max_tries=20)


# ------------------------------------------------------------ statistics


def test_pure_birth_growth_matches_yule_expectation():
    """With no extinction, E[#lineages at T] = exp(p_dup * T)."""
    p_dup_T = 1.0
    sizes = [
        len(run(seed, generations=1000, mu=1e-3, rho_dup=1.0, rho_ext=0).lineages)
        for seed in range(400)
    ]
    assert np.mean(sizes) == pytest.approx(math.exp(p_dup_T), rel=0.1)


def test_first_duplication_time_is_exponential():
    """Single lineage can't go extinct: waiting time to the first event ~ Exp(p_dup)."""
    p_dup, horizon = 2e-3, 1000
    n, within_half = 600, 0
    for seed in range(n):
        r = run(seed, generations=horizon, mu=1e-3, rho_dup=2.0, rho_ext=0)
        if r.events and r.events[0].time < horizon / 2:
            within_half += 1
    expected = 1 - math.exp(-p_dup * horizon / 2)
    assert within_half / n == pytest.approx(expected, abs=0.05)


def test_runaway_growth_is_stopped():
    with pytest.raises(SimulationTooLarge):
        run(0, generations=10**6, mu=1e-3, rho_dup=2.0, rho_ext=0, max_lineages=500)


def test_extinction_never_removes_last_lineage_even_at_high_rate():
    for seed in range(20):
        r = run(seed, generations=2000, mu=1e-3, rho_dup=1.0, rho_ext=50.0)
        assert len(r.extant) >= 1


def test_substitutions_accumulate_at_rate_mu():
    r = run(3, generations=500, mu=2e-3, rho_dup=0, rho_ext=0, model="jukescantor")
    anc = np.array(list(ANCESTOR))
    out = np.array(list(r.lineages[0].seq))
    expected = 0.75 * (1 - math.exp(-4 * 2e-3 * 500 / 3))
    assert (anc != out).mean() == pytest.approx(expected, abs=0.1)  # 200 sites


# ------------------------------------------------------------ efficiency


def test_cost_scales_with_events_not_generations():
    start = time.perf_counter()
    r = run(0, generations=10**9, mu=1e-9, rho_dup=3.0, rho_ext=2.5)
    assert time.perf_counter() - start < 5
    assert len(r.lineages) >= 1


# --------------------------------------------------- rate variation in runs


def test_site_rates_are_shared_by_every_lineage():
    r = run(4, generations=2000, mu=1e-3, rho_dup=3.0, rho_ext=2.5, pinvar=0.5, alpha=0.5)
    assert len(r.lineages) > 1
    invariant = np.flatnonzero(np.asarray(r.site_rates) == 0)
    assert len(invariant) > 50
    for lin in r.lineages:
        assert all(lin.seq[i] == ANCESTOR[i] for i in invariant)


def test_no_site_rates_by_default():
    assert run(0).site_rates is None


def test_rate_variation_parameters_are_validated():
    with pytest.raises(ValueError):
        run(alpha=-1.0)
    with pytest.raises(ValueError):
        run(pinvar=1.5)
