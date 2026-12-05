import os

import pytest

from repliclade.settings.workspace import Workspace
from repliclade.util import genbank_connector
from repliclade.util.file_util import read_blast_hits

from conftest import EXAMPLES


def test_resolve_input_forms(tmp_path, monkeypatch):
    (tmp_path / "gene.fasta").write_text(">a\nACGT\n")
    sub = tmp_path / "sub"
    sub.mkdir()
    (sub / "other.fasta").write_text(">a\nACGT\n")
    monkeypatch.chdir(tmp_path)
    ws = Workspace(sub)
    assert ws.resolve_input("gene.fasta") == (tmp_path / "gene.fasta").resolve()  # cwd
    assert ws.resolve_input("gene") == (tmp_path / "gene.fasta").resolve()  # suffix added
    assert ws.resolve_input("other") == (sub / "other.fasta").resolve()  # workspace root
    assert ws.resolve_input(str(sub / "other.fasta")) == (sub / "other.fasta").resolve()
    with pytest.raises(FileNotFoundError, match="Looked for"):
        ws.resolve_input("missing")


def test_root_precedence_and_environment(tmp_path, monkeypatch):
    monkeypatch.chdir(tmp_path)
    assert Workspace().root == tmp_path.resolve()
    other = tmp_path / "home"
    other.mkdir()
    monkeypatch.setenv("REPLICLADE_HOME", str(other))
    assert Workspace().root == other.resolve()
    assert Workspace(tmp_path / "x").root == (tmp_path / "x").resolve()  # explicit wins


def test_paths_are_not_fixed_at_import_time(tmp_path, monkeypatch):
    """Regression: the old settings captured os.getcwd() when first imported."""
    a, b = tmp_path / "a", tmp_path / "b"
    a.mkdir(), b.mkdir()
    monkeypatch.chdir(a)
    first = Workspace().new_run("x").path
    monkeypatch.chdir(b)
    second = Workspace().new_run("x").path
    assert first.parent == a.resolve() / "results"
    assert second.parent == b.resolve() / "results"


def test_run_directories_never_collide(tmp_path):
    ws = Workspace(tmp_path)
    runs = {ws.new_run("same").path for _ in range(5)}
    assert len(runs) == 5 and all(p.is_dir() for p in runs)


def test_run_directory_writers(tmp_path):
    from Bio import Phylo
    from io import StringIO

    run = Workspace(tmp_path).new_run("w")
    fasta = run.write_fasta("x.fasta", [("a", "AC"), ("b", "GT")])
    assert fasta.read_text() == ">a\nAC\n>b\nGT\n"
    assert run.write_json("p.json", {"k": [1, 2]}).read_text().count("k") == 1
    tree = Phylo.read(StringIO("((a:1,b:1):1,c:2);"), "newick")
    assert "a:1" in run.write_tree("t.nwk", tree).read_text()


def test_blast_xml_naming():
    assert Workspace.blast_xml("/data/AGP.fasta").name == "AGP.fasta.xml"


def test_read_blast_hits_on_the_sample():
    hits = read_blast_hits(EXAMPLES / "AGP.fasta.xml")
    assert len(hits) > 5
    title, seq = hits[0]
    assert title and set(seq) <= set("ACGTN-")


def test_ncbi_credentials_come_from_the_environment(monkeypatch):
    from Bio import Entrez

    monkeypatch.delenv("NCBI_EMAIL", raising=False)
    with pytest.raises(RuntimeError, match="NCBI_EMAIL"):
        genbank_connector.GenBankConnector()
    monkeypatch.setenv("NCBI_EMAIL", "someone@example.org")
    monkeypatch.setenv("NCBI_API_KEY", "abc123")
    monkeypatch.setattr(Entrez, "email", None)
    monkeypatch.setattr(Entrez, "api_key", None)
    genbank_connector.GenBankConnector()
    assert Entrez.email == "someone@example.org" and Entrez.api_key == "abc123"


def test_no_credentials_are_stored_in_the_package():
    import pathlib

    package = pathlib.Path(genbank_connector.__file__).parent.parent
    for path in package.rglob("*.py"):
        assert "base64" not in path.read_text(), path
