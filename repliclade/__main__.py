import argparse
import sys
from pathlib import Path

import repliclade
from repliclade.common.repliclade_constants import (
    DEFAULT_ALPHA,
    DEFAULT_MU,
    DEFAULT_PINVAR,
    DEFAULT_RHO_DUP,
    DEFAULT_RHO_EXT,
    EVOL_MODELS,
    MIN_EXTANT,
    THETA_METHODS,
)
from repliclade.util.evol_tree import DISTANCES, TREE_METHODS
from repliclade.util.tools import ALIGNERS, ToolError, ToolNotFoundError

_EXPECTED_ERRORS = (ToolNotFoundError, ToolError, FileNotFoundError, RuntimeError, ValueError)


def _prompt_rerun():
    rerun = input("Would you like to rerun Repliclade again? Y or N: ").lower()
    while rerun not in ["y", "n"]:
        rerun = input(
            "Invalid Input. Would you like to rerun Repliclade again? Y or N: "
        ).lower()
    return rerun == "y"


# ------------------------------------------------------------- arguments


def _common_options():
    """Options shared by every command.  SUPPRESS keeps a value given before the
    subcommand from being overwritten by the subcommand's default."""
    parent = argparse.ArgumentParser(add_help=False)
    parent.add_argument(
        "--workdir",
        default=argparse.SUPPRESS,
        help="folder holding the input FASTA/BLAST files; results go to "
        "<workdir>/results/ (default: $REPLICLADE_HOME, else the current directory)",
    )
    parent.add_argument(
        "--seed",
        type=int,
        default=argparse.SUPPRESS,
        help="random seed (always recorded with the results; random if omitted)",
    )
    parent.add_argument(
        "--aligner",
        choices=ALIGNERS,
        default=argparse.SUPPRESS,
        help="multiple sequence aligner (default: the first one found on PATH)",
    )
    parent.add_argument(
        "--no-realign",
        action="store_true",
        default=argparse.SUPPRESS,
        help="build trees from the true (simulated) alignment instead of "
        "re-aligning the simulated sequences",
    )
    return parent


def _model_options(parser):
    g = parser.add_argument_group("simulation settings")
    g.add_argument("--theta-method", choices=THETA_METHODS, help="estimator of θ (default watterson)")
    g.add_argument("--mu", type=float, help=f"substitutions per site per generation (default {DEFAULT_MU})")
    g.add_argument("--coalescent-model", choices=EVOL_MODELS, help="model for the ancestor inference (default hasegawa)")
    g.add_argument("--model", choices=EVOL_MODELS, help="model for the forward simulation (default hasegawa)")
    g.add_argument("--kappa", type=float, help="transition/transversion rate ratio for kimura and hasegawa")
    g.add_argument("--generations", type=int, help="run length in generations (default: the estimated time to the common ancestor)")
    g.add_argument("--years", type=float, help="run length in years (needs --years-per-generation)")
    g.add_argument("--years-per-generation", type=float)
    g.add_argument("--rho-dup", type=float, help=f"duplication rate as a multiple of mu (default {DEFAULT_RHO_DUP})")
    g.add_argument("--rho-ext", type=float, help=f"extinction rate as a multiple of mu (default {DEFAULT_RHO_EXT})")
    g.add_argument("--alpha", type=float, help=f"gamma shape for rate variation among sites (default {DEFAULT_ALPHA})")
    g.add_argument("--no-rate-variation", action="store_true", help="all sites evolve at the same rate")
    g.add_argument("--pinvar", type=float, help=f"proportion of invariant sites (default {DEFAULT_PINVAR})")
    g.add_argument("--min-extant", type=int, help=f"repeat the simulation until this many genes survive (default {MIN_EXTANT})")
    g.add_argument("--distance", dest="tree_distance", choices=DISTANCES, help="distance for nj/upgma (default jc69)")


def build_parser():
    common = _common_options()
    parser = argparse.ArgumentParser(
        prog="repliclade",
        parents=[common],
        description="Simulates the evolution of a gene family (substitutions, "
        "duplications and losses) starting from a real gene, rebuilds its tree, "
        "and scores the result.  Without a command it runs interactively.",
    )
    parser.add_argument("--version", action="version", version=repliclade.__version__)
    sub = parser.add_subparsers(dest="command", metavar="command")

    run = sub.add_parser("run", parents=[common], help="one unattended simulation", description="Runs the whole pipeline once without asking questions.")
    run.add_argument("input", help="FASTA file of the gene to start from (BLAST results are looked up next to it)")
    run.add_argument("--tree-method", choices=TREE_METHODS, help="tree-building method (default nj)")
    _model_options(run)

    bench = sub.add_parser(
        "benchmark",
        parents=[common],
        help="many replicates, scoring tree methods against the true tree",
        description="Simulates many gene families and scores every tree-building "
        "method on the same sequences with the Robinson-Foulds distance.",
    )
    bench.add_argument("input", help="FASTA file of the gene to start from (its BLAST results must exist)")
    bench.add_argument("-n", "--replicates", type=int, default=20, help="number of simulated families (default 20)")
    bench.add_argument("--methods", nargs="+", choices=TREE_METHODS, default=["nj", "upgma", "parsimony"], help="tree-building methods to compare (default: nj upgma parsimony)")
    bench.add_argument("--save-trees", action="store_true", help="also save every true and inferred tree")
    _model_options(bench)

    score = sub.add_parser("score", help="Robinson-Foulds distance of a run's inferred tree(s) to its true tree", description="For each run folder, compares inferred_*.nwk with true_tree.nwk.")
    score.add_argument("runs", nargs="+", type=Path, help="run folders written by `repliclade run`")
    return parser


_CONFIG_FIELDS = (
    "theta_method mu coalescent_model model kappa generations years years_per_generation "
    "rho_dup rho_ext alpha pinvar min_extant tree_distance tree_method"
).split()


def config_from_args(args):
    """A PipelineConfig from the options that were actually given."""
    from repliclade.sim.config import PipelineConfig

    values = {
        name: getattr(args, name)
        for name in _CONFIG_FIELDS
        if getattr(args, name, None) is not None
    }
    if getattr(args, "no_rate_variation", False):
        values["alpha"] = None
    return PipelineConfig(input=args.input, **values)


# -------------------------------------------------------------- commands


def _simulator(args, answers=None, seed=None, min_extant=MIN_EXTANT):
    from repliclade.sim.simulator import Simulator

    return Simulator(
        seed=seed if seed is not None else getattr(args, "seed", None),
        realign=not getattr(args, "no_realign", False),
        aligner=getattr(args, "aligner", None),
        workdir=getattr(args, "workdir", None),
        answers=answers,
        min_extant=min_extant,
    )


def cmd_interactive(args):
    seed = getattr(args, "seed", None)
    while True:
        _simulator(args, seed=seed).run_simulation()
        seed = None  # reruns draw fresh seeds
        if not _prompt_rerun():
            return 0


def cmd_run(args):
    from repliclade.sim.config import ConfigAnswers

    config = config_from_args(args)
    _simulator(args, ConfigAnswers(config), min_extant=config.min_extant).run_simulation()
    return 0


def cmd_benchmark(args):
    from repliclade.sim.benchmark import run_benchmark
    import secrets

    config = config_from_args(args)
    seed = getattr(args, "seed", None)
    if seed is None:
        seed = secrets.randbits(32)
    run_benchmark(
        config,
        methods=args.methods,
        replicates=args.replicates,
        seed=seed,
        workdir=getattr(args, "workdir", None),
        aligner=getattr(args, "aligner", None),
        realign=not getattr(args, "no_realign", False),
        save_trees=args.save_trees,
    )
    print(f"(seed {seed}: rerun with --seed {seed} to reproduce this benchmark)")
    return 0


def cmd_score(args):
    from Bio import Phylo

    from repliclade.util.treecompare import robinson_foulds

    print(f"{'run':<42}{'method':<14}{'RF':>4}{'nRF':>8}{'splits found':>14}")
    status = 0
    for run in args.runs:
        true_path = run / "true_tree.nwk"
        inferred = sorted(run.glob("inferred_*.nwk"))
        if not true_path.exists() or not inferred:
            print(f"{run.name:<42}no true_tree.nwk / inferred_*.nwk here", file=sys.stderr)
            status = 1
            continue
        true = Phylo.read(true_path, "newick")
        for path in inferred:
            rf = robinson_foulds(Phylo.read(path, "newick"), true)
            method = path.stem.replace("inferred_", "")
            print(f"{run.name:<42}{method:<14}{rf.distance:>4}{rf.normalized:>8.3f}{rf.recovered:>14.3f}")
    return status


def main(argv=None):
    args = build_parser().parse_args(argv)
    handlers = {None: cmd_interactive, "run": cmd_run, "benchmark": cmd_benchmark, "score": cmd_score}
    try:
        return handlers[args.command](args)
    except _EXPECTED_ERRORS as exc:
        print(f"repliclade: error: {exc}", file=sys.stderr)
        return 1
    except KeyboardInterrupt:
        print()
        return 130


if __name__ == "__main__":
    sys.exit(main())
