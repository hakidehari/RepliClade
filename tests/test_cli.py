import csv
import json
import shutil

import pytest

from repliclade.__main__ import build_parser, config_from_args, main

from conftest import EXAMPLES


@pytest.fixture
def workdir(tmp_path):
    for name in ("AGP.fasta", "AGP.fasta.xml"):
        shutil.copy(EXAMPLES / name, tmp_path / name)
    return tmp_path


def parse(*argv):
    return build_parser().parse_args(list(argv))


def test_global_options_work_before_or_after_the_command():
    a = parse("--seed", "5", "--workdir", "/w", "run", "x.fasta")
    b = parse("run", "x.fasta", "--seed", "5", "--workdir", "/w")
    assert (a.seed, a.workdir) == (b.seed, b.workdir) == (5, "/w")
    assert not hasattr(parse("run", "x.fasta"), "seed")  # not clobbered by defaults


def test_config_from_args_uses_defaults_only_where_nothing_given():
    c = config_from_args(parse("run", "x.fasta", "--model", "kimura", "--rho-dup", "2", "--tree-method", "ml"))
    assert (c.model, c.rho_dup, c.tree_method) == ("kimura", 2.0, "ml")
    assert c.rho_ext == 1.0 and c.alpha == 0.5 and c.tree_distance == "jc69"
    assert config_from_args(parse("run", "x", "--no-rate-variation")).alpha is None
    assert config_from_args(parse("run", "x", "--distance", "k2p")).tree_distance == "k2p"


def test_version(capsys):
    with pytest.raises(SystemExit) as exit_info:
        main(["--version"])
    assert exit_info.value.code == 0
    assert capsys.readouterr().out.strip() == "0.2.0"


def test_run_command_end_to_end(workdir, stub_tools, capsys):
    stub_tools("muscle5")
    code = main([
        "--workdir", str(workdir), "--seed", "4", "--no-realign",
        "run", "AGP.fasta", "--generations", "60000", "--tree-method", "upgma",
    ])
    assert code == 0
    (run,) = (workdir / "results").iterdir()
    params = json.loads((run / "parameters.json").read_text())
    assert params["seed"] == 4 and params["tree_method"] == "upgma"
    assert (run / "inferred_upgma.nwk").exists()


def test_errors_are_reported_without_a_traceback(workdir, stub_tools, capsys):
    stub_tools()  # no aligner
    assert main(["--workdir", str(workdir), "run", "AGP.fasta"]) == 1
    assert "aligner" in capsys.readouterr().err
    assert main(["--workdir", str(workdir), "run", "missing.fasta"]) == 1
    assert "not found" in capsys.readouterr().err
    assert main(["--workdir", str(workdir), "run", "AGP.fasta", "--years", "5"]) == 1
    assert "years" in capsys.readouterr().err


def test_benchmark_and_score_commands(workdir, stub_tools, capsys):
    stub_tools("muscle5")
    code = main([
        "--workdir", str(workdir), "--seed", "9", "--no-realign",
        "benchmark", "AGP.fasta", "-n", "3", "--generations", "60000",
        "--methods", "nj", "upgma", "parsimony", "--save-trees",
    ])
    assert code == 0
    out = capsys.readouterr().out
    assert "rerun with --seed 9" in out and "nj" in out and "parsimony" in out
    (run,) = (workdir / "results").iterdir()
    rows = list(csv.DictReader(open(run / "benchmark.csv")))
    assert len(rows) == 9  # 3 replicates x 3 methods
    assert {r["method"] for r in rows} == {"nj", "upgma", "parsimony"}
    assert all(r["error"] == "" for r in rows)
    assert all(0.0 <= float(r["normalized_rf"]) <= 1.0 for r in rows)
    # the three methods of one replicate saw the same family
    first = [r for r in rows if r["replicate"] == "0"]
    assert len({r["n_extant"] for r in first}) == 1
    assert len(list((run / "trees").glob("*.nwk"))) == 3 * 4  # 3 methods + truth
    assert list(csv.DictReader(open(run / "summary.csv")))[0]["method"] == "nj"

    # a single `run` folder can be scored too
    main(["--workdir", str(workdir), "--seed", "1", "--no-realign", "run", "AGP.fasta", "--generations", "60000"])
    capsys.readouterr()
    single = next(p for p in (workdir / "results").iterdir() if p.name.startswith("AGP_"))
    assert main(["score", str(single)]) == 0
    assert "nj" in capsys.readouterr().out
    assert main(["score", str(workdir)]) == 1  # not a run folder


def test_benchmark_is_reproducible_and_validates(workdir, stub_tools):
    stub_tools("muscle5")
    from repliclade.sim.benchmark import run_benchmark
    from repliclade.sim.config import PipelineConfig

    cfg = PipelineConfig("AGP.fasta", generations=60000)
    kw = dict(workdir=workdir, realign=False, progress=lambda *_: None)
    a = run_benchmark(cfg, ["nj"], 3, seed=5, **kw)
    b = run_benchmark(cfg, ["nj"], 3, seed=5, **kw)
    c = run_benchmark(cfg, ["nj"], 3, seed=6, **kw)
    key = lambda res: [(r["n_extant"], r["rf"]) for r in res.rows]
    assert key(a) == key(b)
    with pytest.raises(ValueError):
        run_benchmark(cfg, [], 3, seed=1, **kw)
    with pytest.raises(ValueError):
        run_benchmark(cfg, ["bogus"], 3, seed=1, **kw)
    with pytest.raises(ValueError):
        run_benchmark(cfg, ["nj"], 0, seed=1, **kw)


def test_benchmark_needs_phyml_for_ml_and_blast_results(workdir, stub_tools):
    stub_tools("muscle5")
    from repliclade.sim.benchmark import run_benchmark
    from repliclade.sim.config import PipelineConfig
    from repliclade.util.tools import ToolNotFoundError

    kw = dict(workdir=workdir, realign=False, progress=lambda *_: None)
    with pytest.raises(ToolNotFoundError):
        run_benchmark(PipelineConfig("AGP.fasta"), ["ml"], 1, seed=1, **kw)
    (workdir / "AGP.fasta.xml").unlink()
    with pytest.raises(FileNotFoundError, match="BLAST"):
        run_benchmark(PipelineConfig("AGP.fasta"), ["nj"], 1, seed=1, **kw)
