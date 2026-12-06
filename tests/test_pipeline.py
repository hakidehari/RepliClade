"""End-to-end tests of Simulator.run_simulation with every answer supplied by a config."""
import json
import shutil

import pytest
from Bio import Phylo

from repliclade.sim import simulator
from repliclade.sim.config import ConfigAnswers, PipelineConfig
from repliclade.util.tools import ToolNotFoundError

from conftest import EXAMPLES

CONFIG = dict(
    input="AGP.fasta",
    generations=80000,
    rho_dup=2.0,
    rho_ext=1.0,
    alpha=0.5,
    tree_method="nj",
)


@pytest.fixture
def workdir(tmp_path):
    """A workspace holding the sample input and its BLAST hits."""
    for name in ("AGP.fasta", "AGP.fasta.xml"):
        shutil.copy(EXAMPLES / name, tmp_path / name)
    return tmp_path


def make(workdir, seed=3, realign=True, **overrides):
    config = PipelineConfig(**{**CONFIG, **overrides})
    return simulator.Simulator(
        seed=seed,
        realign=realign,
        workdir=workdir,
        answers=ConfigAnswers(config),
        min_extant=config.min_extant,
    )


@pytest.mark.parametrize("realign", [True, False])
def test_full_pipeline_with_distance_method(workdir, stub_tools, realign):
    stub_tools("muscle5")
    out = make(workdir, realign=realign).run_simulation()

    assert out.name == "AGP" and len(out.input_alignment) > 3
    assert set(out.ancestor) <= set("ACGT") and len(out.ancestor) > 100
    assert len(out.sequences) == len(out.simulation.extant) >= 3
    leaves = sorted(c.name for c in out.inferred_tree.get_terminals())
    assert leaves == sorted(n for n, _ in out.sequences)
    assert leaves == sorted(c.name for c in out.true_tree.get_terminals())

    # every output of the run is in one folder under <workdir>/results
    run = out.run_dir
    assert run.parent == workdir / "results" and run.name.startswith("AGP_")
    expected = {
        "homologs.fasta",
        "homologs_aligned.fasta",
        "ancestor.fasta",
        "events.json",
        "simulated_sequences.fasta",
        "inferred_nj.nwk",
        "true_tree.nwk",
        "parameters.json",
    }
    if realign:
        expected.add("simulated_aligned.fasta")
    assert {p.name for p in run.iterdir()} == expected
    for name in ("inferred_nj.nwk", "true_tree.nwk"):
        assert len(Phylo.read(run / name, "newick").get_terminals()) == len(out.sequences)

    params = json.loads((run / "parameters.json").read_text())
    assert params["seed"] == 3 and params["realign"] is realign
    assert params["simulation"]["alpha"] == 0.5 and params["tree_method"] == "nj"
    assert params["simulation"]["generations"] == 80000
    assert params["tree_distance"] == "jc69"
    assert not (workdir / "AGP.fasta.fasta").exists()  # nothing written beside inputs


def test_full_pipeline_with_maximum_likelihood(workdir, stub_tools, real_phyml, monkeypatch):
    bindir = stub_tools("muscle5")
    monkeypatch.setenv("PATH", f"{bindir}")  # aligner stand-in only; PhyML via env var
    out = make(workdir, realign=False, tree_method="ml").run_simulation()
    assert out.method == "ml"
    assert sorted(c.name for c in out.inferred_tree.get_terminals()) == sorted(
        n for n, _ in out.sequences
    )


@pytest.mark.parametrize("method", ["upgma", "parsimony"])
def test_other_tree_methods(workdir, stub_tools, method):
    stub_tools("muscle5")
    out = make(workdir, realign=False, tree_method=method).run_simulation()
    assert out.method == method and (out.run_dir / f"inferred_{method}.nwk").exists()


def test_pipeline_is_reproducible(workdir, stub_tools):
    stub_tools("muscle5")
    a = make(workdir, seed=11, realign=False).run_simulation()
    b = make(workdir, seed=11, realign=False).run_simulation()
    assert a.ancestor == b.ancestor
    assert a.sequences == b.sequences


def test_unseeded_runs_record_a_seed_that_reproduces_them(workdir, stub_tools):
    stub_tools("muscle5")
    first = make(workdir, seed=None, realign=False).run_simulation()
    assert isinstance(first.seed, int)
    again = make(workdir, seed=first.seed, realign=False).run_simulation()
    assert again.sequences == first.sequences
    assert again.run_dir != first.run_dir  # runs never overwrite each other


def test_run_length_in_years(workdir, stub_tools):
    stub_tools("muscle5")
    out = make(
        workdir, realign=False, generations=None, years=1.0e6, years_per_generation=20.0
    ).run_simulation()
    assert out.simulation.params.generations == 50000


def test_default_run_length_is_the_expected_time_to_the_ancestor(workdir, stub_tools):
    stub_tools("muscle5")
    out = make(workdir, realign=False, generations=None).run_simulation()
    params = json.loads((out.run_dir / "parameters.json").read_text())
    assert out.simulation.params.generations == max(
        1, round(params["population"]["tmrca"])
    )


def test_pipeline_without_an_aligner_explains(workdir, stub_tools):
    stub_tools()
    with pytest.raises(ToolNotFoundError, match="aligner"):
        make(workdir).run_simulation()


def test_missing_input_is_reported(workdir):
    with pytest.raises(FileNotFoundError, match="nonexistent"):
        make(workdir, input="nonexistent").run_simulation()


def test_blast_is_run_when_results_are_missing(workdir, stub_tools, monkeypatch):
    stub_tools("muscle5")
    (workdir / "AGP.fasta.xml").unlink()
    calls = []

    class FakeConnector:
        def blast_fasta(self, fasta_path, xml_path):
            calls.append((fasta_path.name, xml_path.name))
            shutil.copy(EXAMPLES / "AGP.fasta.xml", xml_path)

    monkeypatch.setattr(simulator, "GenBankConnector", FakeConnector)
    out = make(workdir, seed=1, realign=False).run_simulation()
    assert calls == [("AGP.fasta", "AGP.fasta.xml")]
    assert (workdir / "AGP.fasta.xml").exists() and len(out.sequences) >= 3
