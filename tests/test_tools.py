import sys

import numpy as np
import pytest

from repliclade.util import tools
from repliclade.util.tools import (
    ToolError,
    ToolNotFoundError,
    align,
    available_aligners,
    find_tool,
    phyml_tree,
)

from conftest import write_stub

# names that real FASTA headers (e.g. NCBI BLAST titles) contain
RECORDS = [
    ("gb|AJ783768.1| Enterobacter cloacae agp gene", "ACGTACGTAC"),
    ("second one", "ACGTAC"),
    ("third|with:odd chars", "ACGTACGTACGT"),
]


def strip(seq):
    return seq.replace("-", "")


# ---------------------------------------------------------------- discovery


def test_find_tool_reports_how_to_install(stub_tools):
    stub_tools()  # empty PATH
    with pytest.raises(ToolNotFoundError) as err:
        find_tool("muscle")
    assert "conda install" in str(err.value) and "REPLICLADE_MUSCLE" in str(err.value)


def test_environment_variable_overrides_path(stub_tools, tmp_path, monkeypatch):
    stub_tools("mafft")
    custom = write_stub(tmp_path, "my_aligner", "pass")
    monkeypatch.setenv("REPLICLADE_MAFFT", str(custom))
    assert find_tool("mafft") == str(custom)
    monkeypatch.setenv("REPLICLADE_MAFFT", "/nonexistent/mafft")
    with pytest.raises(ToolNotFoundError):
        find_tool("mafft")


def test_available_aligners_in_preference_order(stub_tools):
    assert available_aligners() == []
    stub_tools("clustalo", "mafft")
    assert available_aligners() == ["mafft", "clustalo"]
    stub_tools("muscle5")
    assert available_aligners() == ["muscle", "mafft", "clustalo"]


# ---------------------------------------------------------------- aligning


@pytest.mark.parametrize("flavor", ["muscle3", "muscle5", "mafft", "clustalo"])
def test_align_with_each_aligner(stub_tools, flavor):
    stub_tools(flavor)
    out = align(RECORDS)
    # same names, same order, residues untouched, equal lengths, upper case
    assert [n for n, _ in out] == [n for n, _ in RECORDS]
    assert [strip(s) for _, s in out] == [s for _, s in RECORDS]
    assert len({len(s) for _, s in out}) == 1
    assert all(s == s.upper() and "." not in s for _, s in out)


def test_align_picks_first_available_aligner(stub_tools):
    stub_tools("mafft", "clustalo")
    assert len(align(RECORDS)) == 3  # would raise if it chose a missing tool
    with pytest.raises(ToolNotFoundError):
        align(RECORDS, aligner="muscle")


def test_align_accepts_gapped_and_lowercase_input(stub_tools):
    stub_tools("mafft")
    out = align([("a", "ac-gt"), ("b", "ACG")])
    assert [strip(s) for _, s in out] == ["ACGT", "ACG"]


def test_align_input_validation(stub_tools):
    stub_tools("muscle5")
    with pytest.raises(ValueError):
        align([("only", "ACGT")])
    with pytest.raises(ValueError):
        align([("a", "ACGT"), ("b", "---")])
    with pytest.raises(ValueError):
        tools._align_command("notanaligner", "x", "a", "b")


def test_align_without_any_aligner_explains(stub_tools):
    stub_tools()
    with pytest.raises(ToolNotFoundError) as err:
        align(RECORDS)
    assert "apt install" in str(err.value)


def _bad_tool(tmp_path, monkeypatch, body):
    monkeypatch.setenv("PATH", str(tmp_path))
    write_stub(tmp_path, "mafft", body)


def test_failing_aligner_is_reported(tmp_path, monkeypatch):
    _bad_tool(tmp_path, monkeypatch, "die('boom: bad input')")
    with pytest.raises(ToolError) as err:
        align(RECORDS, "mafft")
    assert "status 2" in str(err.value) and "boom" in str(err.value)


def test_aligner_that_alters_residues_is_rejected(tmp_path, monkeypatch):
    _bad_tool(
        tmp_path,
        monkeypatch,
        "recs = pad(read_fasta(args[2]))\nsys.stdout.write(fasta([(n, s.replace('A', 'T')) for n, s in recs]))",
    )
    with pytest.raises(ToolError, match="altered"):
        align(RECORDS, "mafft")


def test_aligner_that_drops_a_sequence_is_rejected(tmp_path, monkeypatch):
    _bad_tool(tmp_path, monkeypatch, "sys.stdout.write(fasta(pad(read_fasta(args[2]))[:-1]))")
    with pytest.raises(ToolError, match="did not return"):
        align(RECORDS, "mafft")


def test_aligner_with_ragged_output_is_rejected(tmp_path, monkeypatch):
    _bad_tool(tmp_path, monkeypatch, "sys.stdout.write(fasta(read_fasta(args[2])))")
    with pytest.raises(ToolError, match="different lengths"):
        align(RECORDS, "mafft")


def test_aligner_timeout(tmp_path, monkeypatch):
    _bad_tool(tmp_path, monkeypatch, "import time; time.sleep(30)")
    with pytest.raises(ToolError, match="timed out"):
        align(RECORDS, "mafft", timeout=1)


# ------------------------------------------------------------- PhyML (real)


def simulated_records(n_taxa, seed=1, length=1500):
    from repliclade.sim.engine import SimulationParams, simulate_conditioned

    rng = np.random.default_rng([4242, seed])
    ancestor = "".join(rng.choice(list("ACGT"), size=length))
    params = SimulationParams(
        generations=40000, mu=1e-5, rho_dup=2.0, rho_ext=1.0, alpha=0.5
    )
    while True:
        res = simulate_conditioned(ancestor, params, rng, min_extant=n_taxa)
        if len(res.extant) == n_taxa:
            return res, [(f"gene {l.id}|long:name", l.seq) for l in res.extant]


def test_phyml_tree_keeps_original_names(real_phyml):
    _, records = simulated_records(4)
    tree = phyml_tree(records)
    assert sorted(c.name for c in tree.get_terminals()) == sorted(n for n, _ in records)
    assert all(
        c.branch_length is not None and c.branch_length >= 0 for c in tree.get_terminals()
    )


@pytest.mark.parametrize("n", [3, 5])
@pytest.mark.parametrize("model", ["jukescantor", "kimura", "felsenstein", "hasegawa"])
def test_phyml_every_model_and_small_family(real_phyml, model, n):
    _, records = simulated_records(n, seed=2, length=800)
    tree = phyml_tree(records, model=model, gamma=model == "hasegawa")
    assert len(tree.get_terminals()) == n


def test_phyml_validation(real_phyml):
    _, records = simulated_records(3)
    with pytest.raises(ValueError):
        phyml_tree(records[:2])
    with pytest.raises(ValueError):
        phyml_tree(records, model="gtr")
    with pytest.raises(ValueError):
        phyml_tree([("a", "ACGT"), ("b", "ACG"), ("c", "ACGT")])


def test_missing_phyml_explains(stub_tools):
    stub_tools()
    with pytest.raises(ToolNotFoundError):
        phyml_tree([("a", "ACGT"), ("b", "ACGA"), ("c", "ACCA")])


@pytest.mark.parametrize(
    "banner,major",
    [
        ("MUSCLE v3.8.1551 by Robert C. Edgar", 3),  # real `muscle -version` output
        ("muscle 5.3.linux64 [d9725ac]\nBuilt Nov 10 2024 22:58:59", 5),  # real
        ("muscle 5.1.osx64", 5),
        ("something unexpected", 5),  # unparseable: assume the current version
    ],
)
def test_muscle_version_detection_on_real_banners(tmp_path, banner, major):
    exe = write_stub(tmp_path, "muscle", f"print({banner!r})")
    assert tools._muscle_major_version(str(exe)) == major
