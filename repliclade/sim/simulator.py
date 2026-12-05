"""
Interactive pipeline: real gene -> homologs -> ancestor -> simulated family ->
inferred tree.  The scientific work lives in ``repliclade.sim.ancestor`` and
``repliclade.sim.engine``; this module only prompts, prints and writes files.
"""
import copy
import dataclasses
import secrets
import time
from dataclasses import dataclass
from typing import List, Optional, Tuple

from Bio import Phylo

import repliclade
from repliclade.common.repliclade_constants import DEFAULT_MU, MIN_EXTANT
from repliclade.settings.workspace import Workspace
from repliclade.sim.config import PromptAnswers
from repliclade.sim.ancestor import estimate_population, infer_ancestor
from repliclade.sim.engine import SimulationParams, simulate_conditioned
from repliclade.util.evol_tree import build_tree
from repliclade.util.evolve import as_rng
from repliclade.util.file_util import read_blast_hits
from repliclade.util.genbank_connector import GenBankConnector
from repliclade.util.seq_util import column_entropy
from repliclade.util.tools import align

MAX_EVENTS_PRINTED = 30
MAX_TREE_LEAVES_PRINTED = 40


@dataclass
class PipelineResult:
    """Everything produced by one ``Simulator.run_simulation``."""

    name: str  # input file stem, also the prefix of sequence names
    input_alignment: List[Tuple[str, str]]  # the aligned BLAST homologs
    ancestor: str
    simulation: object  # engine.SimulationResult
    sequences: List[Tuple[str, str]]  # extant sequences, named <name>_sim_<id>
    alignment: List[Tuple[str, str]]  # the alignment the tree was built from
    method: str
    inferred_tree: object
    true_tree: object  # extant gene tree, leaves named like ``sequences``
    run_dir: Optional[object] = None  # folder holding every output file
    seed: Optional[int] = None


class Simulator(object):
    def __init__(
        self,
        seed=None,
        realign=True,
        aligner=None,
        workdir=None,
        answers=None,
        min_extant=MIN_EXTANT,
    ):
        """
        seed: integer seed for a reproducible run.  Without one a random seed is
            drawn and recorded in the run's parameters.json, so any run can be
            repeated.  (A numpy Generator is also accepted; its seed is unknown.)
        realign: re-align the simulated sequences before inferring a tree, as one
            would for real data.  The true alignment is known by construction (no
            indels are simulated), so False tests tree methods without alignment
            error.
        aligner: 'muscle', 'mafft' or 'clustalo' (default: the first one found)
        workdir: folder for inputs and the ``results/`` output folder (default:
            $REPLICLADE_HOME, else the current directory)
        answers: where settings come from (see repliclade.sim.config): the
            default asks the user; pass ``ConfigAnswers(config)`` to run unattended
        min_extant: simulations are repeated until at least this many genes survive
        """
        if seed is None:
            seed = secrets.randbits(32)
        self.seed = seed if isinstance(seed, int) else None
        self.rng = as_rng(seed)
        self.realign = realign
        self.aligner = aligner
        self.workspace = Workspace(workdir)
        self.answers = answers if answers is not None else PromptAnswers()
        self.min_extant = min_extant

    # ------------------------------------------------------------ simulation

    def simulate_ancestor(
        self, sequence, mu, coalescence_time, entropy_scores=None, run=None
    ):
        """
        Prompts for the simulation settings, then evolves ``sequence`` forward
        (see repliclade.sim.engine) and reports/logs what happened.

        mu: expected substitutions per site per generation
        coalescence_time: expected generations to the ancestor (suggests a run length)
        run: optional RunDirectory; the event log is saved there
        Returns the engine's SimulationResult.
        """
        generations = self.answers.generations(coalescence_time)
        evol_model = self.answers.simulation_model()
        rho_dup, rho_ext = self.answers.event_rates(mu, generations)
        alpha, pinvar = self.answers.rate_variation()

        params = SimulationParams(
            generations=generations,
            mu=mu,
            model=evol_model,
            kappa=self.answers.kappa(),
            rho_dup=rho_dup,
            rho_ext=rho_ext,
            alpha=alpha,
            pinvar=pinvar,
        )

        print("Beginning simulation...")
        start = time.time()
        result = simulate_conditioned(
            sequence, params, self.rng, min_extant=self.min_extant
        )
        print("Simulation Complete.")
        print("Time elapsed: {} seconds".format(time.time() - start))

        n_dup = sum(e.kind == "duplication" for e in result.events)
        n_ext = len(result.events) - n_dup
        if len(result.events) <= MAX_EVENTS_PRINTED:
            for event in result.events:
                verb = "duplicated" if event.kind == "duplication" else "went extinct"
                print(f"Sequence {event.lineage} {verb} at generation {event.time:.1f}")
        print(f"{n_dup} duplication and {n_ext} extinction events occurred.")
        print(
            f"{len(result.lineages)} sequences in total: "
            f"{len(result.extant)} extant, {len(result.extinct)} extinct"
        )
        if result.attempts > 1:
            print(
                f"(Kept simulation attempt {result.attempts}: the earlier attempts "
                f"ended with fewer than {self.min_extant} surviving sequences.)"
            )

        if run is not None:
            run.write_json("events.json", [e.to_dict() for e in result.events])

        if len(result.lineages) == 1:
            print("No duplication or extinction events occurred.")
        elif len(result.lineages) <= MAX_TREE_LEAVES_PRINTED:
            Phylo.draw_ascii(result.extant_gene_tree)
        else:
            print("Tree not printed (too many sequences); the event log was saved.")
        return result

    # -------------------------------------------------------------- pipeline

    def _blast_if_needed(self, fasta_path, xml_path):
        if xml_path.exists():
            return
        print(
            f"No BLAST results found at {xml_path}.  Running BLAST against NCBI "
            "nt; this can take several minutes..."
        )
        GenBankConnector().blast_fasta(fasta_path, xml_path)

    def run_simulation(self):
        fasta_path = self.workspace.resolve_input(self.answers.input_file())
        stem = fasta_path.name.replace(".fasta", "").replace(".FASTA", "")
        xml_path = self.workspace.blast_xml(fasta_path)
        self._blast_if_needed(fasta_path, xml_path)

        run = self.workspace.new_run(stem)
        print(f"Writing results to {run.path}")

        homologs = read_blast_hits(xml_path)
        run.write_fasta("homologs.fasta", homologs)

        print("Aligning the homologous sequences...")
        input_alignment = align(homologs, self.aligner)
        run.write_fasta("homologs_aligned.fasta", input_alignment)
        aligned_seqs = [seq for _, seq in input_alignment]

        entropy_scores = column_entropy(aligned_seqs)
        average_entropy = sum(entropy_scores.values()) / len(entropy_scores)
        print(f"Average entropy over all of the sequences: {average_entropy}")

        theta_method = self.answers.theta_method()
        mu = self.answers.mutation_rate(DEFAULT_MU)
        estimate = estimate_population(aligned_seqs, mu, method=theta_method)
        print(
            f"θ per site = {estimate.theta_per_site:.4g} ({estimate.segregating_sites} "
            f"variable of {estimate.sites_used} usable sites), effective population "
            f"size Ne = {estimate.ne:.4g}, expected time to the common ancestor = "
            f"{estimate.tmrca:.4g} generations"
        )

        coalescent_model = self.answers.coalescent_model()
        print("Simulating the coalescent...")
        ancestor = infer_ancestor(
            aligned_seqs, estimate.ne, mu, model=coalescent_model, rng=self.rng
        )
        print(
            f"Ancestral sequence inferred ({len(ancestor.sequence)} bp), "
            f"{ancestor.tmrca:.4g} generations back:\n{ancestor.sequence}"
        )
        run.write_fasta("ancestor.fasta", [(f"{stem}_ancestor", ancestor.sequence)])

        result = self.simulate_ancestor(
            ancestor.sequence, mu, estimate.tmrca, entropy_scores, run=run
        )

        # only extant genes are observable in real data
        sequences = [(f"{stem}_sim_{l.id}", l.seq) for l in result.extant]
        run.write_fasta("simulated_sequences.fasta", sequences)

        if self.realign:
            print("Re-aligning the simulated sequences...")
            alignment = align(sequences, self.aligner)
            run.write_fasta("simulated_aligned.fasta", alignment)
        else:
            alignment = sequences  # aligned by construction

        method = self.answers.tree_method()
        distance = self.answers.tree_distance()
        print(f"Building a {method} tree...")
        inferred = build_tree(alignment, method=method, distance=distance)

        true_tree = copy.deepcopy(result.extant_gene_tree)
        for leaf in true_tree.get_terminals():
            leaf.name = f"{stem}_sim_{leaf.name}"

        if len(sequences) <= MAX_TREE_LEAVES_PRINTED:
            print("Inferred tree:")
            Phylo.draw_ascii(inferred)
        run.write_tree(f"inferred_{method}.nwk", inferred)
        run.write_tree("true_tree.nwk", true_tree)

        run.write_json(
            "parameters.json",
            {
                "repliclade_version": repliclade.__version__,
                "seed": self.seed,
                "input": str(fasta_path),
                "aligner": self.aligner,
                "realign": self.realign,
                "theta_method": theta_method,
                "coalescent_model": coalescent_model,
                "population": dataclasses.asdict(estimate),
                "ancestor_tmrca_generations": ancestor.tmrca,
                "simulation": dataclasses.asdict(result.params),
                "simulation_attempts": result.attempts,
                "min_extant": self.min_extant,
                "tree_method": method,
                "tree_distance": distance,
            },
        )
        print(f"All results are in {run.path}")

        return PipelineResult(
            stem,
            input_alignment,
            ancestor.sequence,
            result,
            sequences,
            alignment,
            method,
            inferred,
            true_tree,
            run.path,
            self.seed,
        )

    @staticmethod
    def fetch_gene_sequence_from_genbank(genes):
        return GenBankConnector().fetch_sequences(genes)
