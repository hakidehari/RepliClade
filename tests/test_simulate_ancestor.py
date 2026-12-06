"""Tests of the Simulator.simulate_ancestor wrapper around the engine."""
import pytest

from repliclade.settings.workspace import Workspace
from repliclade.sim import simulator
from repliclade.sim.config import ConfigAnswers, PipelineConfig
from repliclade.util.evolve import Felsenstein, HKY85, JukesCantor, Kimura


def make(model="hasegawa", **overrides):
    config = PipelineConfig(
        "x.fasta",
        model=model,
        generations=40,
        rho_dup=0.0,
        rho_ext=0.0,
        alpha=None,
        min_extant=1,  # no events -> a single lineage
        **overrides,
    )
    return simulator.Simulator(
        seed=1, answers=ConfigAnswers(config), min_extant=config.min_extant
    )


@pytest.mark.parametrize(
    "name,cls",
    [
        ("jukescantor", JukesCantor),
        ("kimura", Kimura),
        ("felsenstein", Felsenstein),
        ("hasegawa", HKY85),
    ],
)
def test_simulate_ancestor_uses_requested_model(monkeypatch, name, cls):
    elapsed = []
    orig = cls.evolve

    def spy(self, seq, dt=1.0):
        elapsed.append(dt)
        return orig(self, seq, dt)

    monkeypatch.setattr(cls, "evolve", spy)
    result = make(name).simulate_ancestor("ACGT" * 25, 1e-2, 1000)
    assert sum(elapsed) == 40  # the one lineage was evolved for every generation
    assert len(result.lineages) == 1 and result.lineages[0].alive


def test_kappa_and_rate_variation_reach_the_engine():
    sim = make("kimura", kappa=7.0)
    result = sim.simulate_ancestor("ACGT" * 25, 1e-2, 1000)
    assert result.params.kappa == 7.0 and result.params.alpha is None
    config = PipelineConfig("x", generations=40, alpha=0.3, pinvar=0.2, rho_dup=0, rho_ext=0, min_extant=1)
    sim = simulator.Simulator(seed=1, answers=ConfigAnswers(config), min_extant=1)
    result = sim.simulate_ancestor("ACGT" * 25, 1e-2, 1000)
    assert (result.params.alpha, result.params.pinvar) == (0.3, 0.2)
    assert result.site_rates is not None


def test_simulate_ancestor_saves_the_event_log(tmp_path):
    config = PipelineConfig(
        "x", generations=200000, rho_dup=1.0, rho_ext=1.0, min_extant=3, alpha=None
    )
    sim = simulator.Simulator(seed=2, answers=ConfigAnswers(config), min_extant=3)
    run = Workspace(tmp_path).new_run("t")
    result = sim.simulate_ancestor("ACGT" * 25, 1e-4, 1000, run=run)
    assert len(result.extant) >= 3
    assert (run.path / "events.json").exists()
