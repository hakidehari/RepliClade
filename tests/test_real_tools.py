"""
Tests against the real external programs.  Each test is skipped unless the
program is installed (on PATH, or via REPLICLADE_<NAME>), so the suite still
passes on a machine without them.

    conda install -c bioconda muscle mafft clustalo phyml     # or apt install ...
    pytest tests/test_real_tools.py -v
"""
import json
import os
import shutil

import pytest

from repliclade.util.file_util import read_blast_hits
from repliclade.util.tools import ALIGNERS, ToolNotFoundError, align, find_tool

from conftest import EXAMPLES


def installed(name):
    try:
        find_tool(name)
        return True
    except ToolNotFoundError:
        return False


needs = {
    name: pytest.mark.skipif(not installed(name), reason=f"{name} is not installed")
    for name in ALIGNERS
}
aligner_params = [pytest.param(name, marks=needs[name], id=name) for name in ALIGNERS]


@pytest.fixture(scope="module")
def homologs():
    return read_blast_hits(EXAMPLES / "AGP.fasta.xml")


def column_signatures(alignment):
    """Aligned residue pairings, independent of how many gap columns surround them."""
    counters, signatures = [0] * len(alignment), set()
    for col in range(len(alignment[0][1])):
        present = []
        for i, (_, seq) in enumerate(alignment):
            if seq[col] != "-":
                present.append((i, counters[i]))
                counters[i] += 1
        if len(present) > 1:
            signatures.add(tuple(present))
    return signatures


@pytest.mark.parametrize("aligner", aligner_params)
def test_real_aligner_on_blast_hits(aligner, homologs):
    out = align(homologs, aligner)
    assert [n for n, _ in out] == [n for n, _ in homologs]
    originals = {n: s.replace("-", "").upper() for n, s in homologs}
    assert all(s.replace("-", "") == originals[n] for n, s in out)
    assert len({len(s) for _, s in out}) == 1


@pytest.mark.parametrize("aligner", aligner_params)
def test_real_aligner_handles_indels_and_odd_names(aligner):
    """A real alignment problem: an insertion in one sequence, awkward FASTA headers."""
    core = "ATGGCGTTAGCCGATTACGGATCCTAAGGTTCACGGATCCGATTGACCAGT"
    records = [
        ("gb|X1.1| Some bacterium agp gene, complete cds", core),
        ("seq two (variant)", core[:20] + "TTTTTTTTT" + core[20:]),  # 9 bp insertion
        ("three:3 | extra words", core[:30] + core[33:]),  # 3 bp deletion
        ("four", core),
    ]
    out = align(records, aligner)
    assert [n for n, _ in out] == [n for n, _ in records]
    assert [s.replace("-", "") for _, s in out] == [s for _, s in records]
    width = len(out[0][1])
    assert width >= len(core) + 9  # room for the insertion
    assert out[1][1].count("-") == width - len(records[1][1])
    assert sum(s.count("-") for _, s in out) > 0  # real gaps were introduced


def test_aligners_agree_on_easy_data(homologs):
    available = [a for a in ALIGNERS if installed(a)]
    if len(available) < 2:
        pytest.skip("needs at least two aligners")
    sigs = {a: column_signatures(align(homologs, a)) for a in available}
    for a in available:
        for b in available:
            if a < b:
                shared = len(sigs[a] & sigs[b]) / max(len(sigs[a]), 1)
                assert shared > 0.95, (a, b, shared)


@pytest.fixture
def workdir(tmp_path):
    for name in ("AGP.fasta", "AGP.fasta.xml"):
        shutil.copy(EXAMPLES / name, tmp_path / name)
    return tmp_path


@pytest.mark.parametrize("aligner", aligner_params)
def test_full_pipeline_with_a_real_aligner(aligner, workdir):
    from repliclade.sim.config import ConfigAnswers, PipelineConfig
    from repliclade.sim.simulator import Simulator

    config = PipelineConfig("AGP.fasta", generations=80000, rho_dup=2.0, rho_ext=1.0)
    out = Simulator(
        seed=3, aligner=aligner, workdir=workdir, answers=ConfigAnswers(config)
    ).run_simulation()  # realign=True: the simulated sequences go through the aligner
    run = out.run_dir
    assert (run / "simulated_aligned.fasta").exists()
    assert json.loads((run / "parameters.json").read_text())["aligner"] == aligner
    assert len(out.alignment[0][1]) == len(out.sequences[0][1])  # no indels were simulated
    assert sorted(c.name for c in out.inferred_tree.get_terminals()) == sorted(
        n for n, _ in out.sequences
    )


@pytest.mark.skipif(not installed("phyml"), reason="phyml is not installed")
@pytest.mark.parametrize("aligner", aligner_params[:1] or [None])
def test_benchmark_with_real_aligner_and_phyml(aligner, workdir):
    if aligner is None or not installed(aligner):
        pytest.skip("no aligner installed")
    from repliclade.sim.benchmark import run_benchmark
    from repliclade.sim.config import PipelineConfig

    config = PipelineConfig("AGP.fasta", generations=80000, rho_dup=2.0, rho_ext=1.0)
    result = run_benchmark(
        config, ["nj", "upgma", "parsimony", "ml"], 3, seed=2, workdir=workdir,
        aligner=aligner, realign=True, progress=lambda *_: None,
    )
    assert len(result.rows) == 12 and all(r["error"] == "" for r in result.rows)
    assert all(0 <= r["normalized_rf"] <= 1 for r in result.rows)
