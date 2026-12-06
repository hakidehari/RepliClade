"""
Batch benchmark: how well do tree-building methods recover a simulated history?

For each replicate the pipeline draws an ancestor, simulates a gene family from
it (with duplications and losses), optionally re-aligns the extant sequences, and
then builds a tree with *every* requested method from the *same* sequences, so
methods are compared on identical data (a paired design).  Each inferred tree is
scored against the true tree of the surviving genes with the Robinson-Foulds
distance (see ``repliclade.util.treecompare``).

Replicates are independent: replicate ``i`` uses the i-th child of
``SeedSequence(seed)`` (numpy.random.SeedSequence.spawn gives statistically
independent streams), so a whole benchmark is reproducible from its seed.

Comparing tree-building methods on data simulated from a known tree is the
standard way to evaluate them (e.g. Kuhner & Felsenstein 1994, Molecular Biology
and Evolution 11:459-468).  Note that a simulation obeying a strict molecular clock
favours clock-based methods such as UPGMA; interpret rankings accordingly.
"""
import csv
import dataclasses
import statistics
import time
from dataclasses import dataclass

import numpy as np

import repliclade
from repliclade.settings.workspace import Workspace
from repliclade.sim.ancestor import estimate_population, infer_ancestor
from repliclade.sim.config import ConfigAnswers
from repliclade.sim.engine import SimulationParams, simulate_conditioned
from repliclade.util.evol_tree import TREE_METHODS, build_tree
from repliclade.util.file_util import read_blast_hits
from repliclade.util.tools import ToolError, ToolNotFoundError, align, find_tool
from repliclade.util.treecompare import robinson_foulds

ROW_FIELDS = [
    "replicate",
    "n_extant",
    "n_extinct",
    "n_duplications",
    "n_extinctions",
    "attempts",
    "method",
    "distance",
    "seconds",
    "rf",
    "normalized_rf",
    "shared_splits",
    "true_splits",
    "inferred_splits",
    "recovered",
    "identical",
    "error",
]


@dataclass
class BenchmarkResult:
    run_dir: object
    rows: list
    summary: list


def summarize(rows):
    """Per-method summary of benchmark rows (errors are counted, not averaged)."""
    out = []
    for method in dict.fromkeys(r["method"] for r in rows):
        mine = [r for r in rows if r["method"] == method]
        ok = [r for r in mine if not r["error"]]
        nrf = [r["normalized_rf"] for r in ok]
        out.append(
            {
                "method": method,
                "replicates": len(mine),
                "failed": len(mine) - len(ok),
                "mean_normalized_rf": statistics.fmean(nrf) if nrf else float("nan"),
                "sd_normalized_rf": statistics.stdev(nrf) if len(nrf) > 1 else 0.0,
                "mean_recovered": statistics.fmean(r["recovered"] for r in ok)
                if ok
                else float("nan"),
                "fraction_identical": statistics.fmean(float(r["identical"]) for r in ok)
                if ok
                else float("nan"),
                "mean_seconds": statistics.fmean(r["seconds"] for r in ok)
                if ok
                else float("nan"),
            }
        )
    return out


def format_summary(summary):
    header = (
        f"{'method':<10}{'n':>5}{'failed':>8}{'nRF (mean±sd)':>20}"
        f"{'splits found':>14}{'exact tree':>12}{'sec/tree':>10}"
    )
    lines = [header, "-" * len(header)]
    for s in summary:
        lines.append(
            f"{s['method']:<10}{s['replicates']:>5}{s['failed']:>8}"
            f"{s['mean_normalized_rf']:>13.3f} ± {s['sd_normalized_rf']:.3f}"
            f"{s['mean_recovered']:>14.3f}{s['fraction_identical']:>12.3f}"
            f"{s['mean_seconds']:>10.3f}"
        )
    return "\n".join(lines)


def _check_tools(methods, realign, aligner):
    if "ml" in methods:
        find_tool("phyml")
    if realign and aligner:
        find_tool(aligner)


def run_benchmark(
    config,
    methods,
    replicates,
    seed,
    workdir=None,
    aligner=None,
    realign=True,
    save_trees=False,
    progress=print,
):
    """
    Runs ``replicates`` simulations from the gene in ``config.input`` and scores
    every method in ``methods``.  Writes ``benchmark.csv`` (one row per replicate
    and method), ``summary.csv`` and ``parameters.json`` to a new results folder.
    """
    for m in methods:
        if m not in TREE_METHODS:
            raise ValueError(f"unknown method {m!r}; choose from {list(TREE_METHODS)}")
    if not methods:
        raise ValueError("give at least one tree-building method")
    if replicates < 1:
        raise ValueError("replicates must be at least 1")
    _check_tools(methods, realign, aligner)

    workspace = Workspace(workdir)
    fasta_path = workspace.resolve_input(config.input)
    stem = fasta_path.name.replace(".fasta", "").replace(".FASTA", "")
    xml_path = workspace.blast_xml(fasta_path)
    if not xml_path.exists():
        raise FileNotFoundError(
            f"BLAST results {xml_path} not found; run `repliclade run` once (or "
            "BLAST the sequence yourself) first."
        )
    run = workspace.new_run(f"benchmark_{stem}")
    progress(f"Writing results to {run.path}")

    answers = ConfigAnswers(config)
    homologs = read_blast_hits(xml_path)
    progress(f"Aligning {len(homologs)} homologous sequences...")
    input_alignment = align(homologs, aligner)
    run.write_fasta("homologs_aligned.fasta", input_alignment)
    aligned = [seq for _, seq in input_alignment]
    estimate = estimate_population(aligned, config.mu, method=config.theta_method)
    generations = answers.generations(estimate.tmrca)
    progress(
        f"Ne = {estimate.ne:.4g}; simulating {generations} generations "
        f"(expected time to the common ancestor {estimate.tmrca:.4g})"
    )
    params = SimulationParams(
        generations=generations,
        mu=config.mu,
        model=config.model,
        kappa=config.kappa,
        rho_dup=config.rho_dup,
        rho_ext=config.rho_ext,
        alpha=config.alpha,
        pinvar=config.pinvar,
    )

    rows = []
    children = np.random.SeedSequence(seed).spawn(replicates)
    for rep, child in enumerate(children):
        rng = np.random.default_rng(child)
        ancestor = infer_ancestor(
            aligned, estimate.ne, config.mu, model=config.coalescent_model, rng=rng
        )
        sim = simulate_conditioned(
            ancestor.sequence, params, rng, min_extant=config.min_extant
        )
        sequences = [(f"{stem}_sim_{l.id}", l.seq) for l in sim.extant]
        alignment = align(sequences, aligner) if realign else sequences
        true_tree = sim.extant_gene_tree
        for leaf in true_tree.get_terminals():
            leaf.name = f"{stem}_sim_{leaf.name}"

        base = {
            "replicate": rep,
            "n_extant": len(sim.extant),
            "n_extinct": len(sim.extinct),
            "n_duplications": sum(e.kind == "duplication" for e in sim.events),
            "n_extinctions": sum(e.kind == "extinction" for e in sim.events),
            "attempts": sim.attempts,
        }
        for method in methods:
            row = dict(base, method=method, error="")
            row["distance"] = config.tree_distance if method in ("nj", "upgma") else ""
            start = time.perf_counter()
            try:
                tree = build_tree(
                    alignment, method=method, distance=config.tree_distance
                )
                row["seconds"] = time.perf_counter() - start
                rf = robinson_foulds(tree, true_tree)
                row.update(
                    rf=rf.distance,
                    normalized_rf=rf.normalized,
                    shared_splits=rf.shared,
                    true_splits=rf.n_true,
                    inferred_splits=rf.n_inferred,
                    recovered=rf.recovered,
                    identical=rf.identical,
                )
                if save_trees:
                    run.write_tree(f"trees/rep{rep:04d}_{method}.nwk", tree)
            except (ToolError, ToolNotFoundError, ValueError) as exc:
                row.update(seconds=time.perf_counter() - start, error=str(exc)[:200])
            rows.append(row)
        if save_trees:
            run.write_tree(f"trees/rep{rep:04d}_true.nwk", true_tree)
        progress(
            f"replicate {rep + 1}/{replicates}: {len(sim.extant)} genes, "
            f"{base['n_duplications']} duplications, {base['n_extinctions']} losses"
        )

    summary = summarize(rows)
    for name, table in (("benchmark.csv", rows), ("summary.csv", summary)):
        with open(run.path / name, "w", newline="") as handle:
            writer = csv.DictWriter(
                handle, fieldnames=ROW_FIELDS if table is rows else list(summary[0])
            )
            writer.writeheader()
            writer.writerows(table)
    run.write_json(
        "parameters.json",
        {
            "repliclade_version": repliclade.__version__,
            "seed": seed,
            "replicates": replicates,
            "methods": list(methods),
            "aligner": aligner,
            "realign": realign,
            "config": dataclasses.asdict(config),
            "population": dataclasses.asdict(estimate),
            "simulation": dataclasses.asdict(params),
        },
    )
    progress("\n" + format_summary(summary))
    return BenchmarkResult(run.path, rows, summary)
