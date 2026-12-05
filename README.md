# RepliClade

RepliClade simulates the evolution of a **gene family** — a gene that mutates, is
duplicated and is lost over time — starting from a real gene, and then checks how
well standard phylogenetic methods can reconstruct that history.

It was written for a Master's thesis at the University of Wisconsin – Whitewater.
Because real gene histories are unknown, RepliClade manufactures one whose true
answer *is* known, so reconstruction methods (neighbour joining, UPGMA, maximum
parsimony, maximum likelihood) can be scored against the truth.

```
real gene ──BLAST──▶ homologs ──align──▶ ancestor ──simulate──▶ extant gene family
 (FASTA)           (NCBI nt)           (coalescent)  duplication,        │
                                                     loss, mutation      ▼
                              true tree  ◀── Robinson–Foulds ──▶  inferred tree
                                                                 (nj/upgma/parsimony/ml)
```

1. **Homologs.** The input gene is BLASTed against NCBI (or an existing BLAST XML
   file is used) and the hits are multiply aligned.
2. **Ancestor.** The alignment gives an estimate of the population-scaled
   mutation rate θ (Watterson or Fay & Wu) and hence an effective population size
   *Ne*. A coalescent simulation over the homologs yields a sampled ancestral
   sequence.
3. **Simulation.** The ancestor evolves forward under a substitution model
   (Jukes–Cantor, Kimura 2-parameter, Felsenstein 81 or HKY85) with optional rate
   variation among sites. Every gene copy can duplicate or be lost. The run is
   repeated until at least three genes survive.
4. **Reconstruction and scoring.** The sequences that survive are (optionally)
   re-aligned, a tree is built with the method of your choice, and it is compared
   with the true tree of the surviving genes.

## Installation

```bash
pip install .            # or, for development:  pip install -e ".[dev]"
```

Requires Python ≥ 3.9 (Biopython, NumPy, SciPy are installed automatically).

RepliClade calls external programs, which are **not** bundled. Install what you
need and make sure it is on your `PATH` (or point `REPLICLADE_<NAME>` at it, e.g.
`REPLICLADE_PHYML=/opt/phyml/bin/phyml`):

| Needed for | Program | Install |
|---|---|---|
| aligning (any one of) | [MUSCLE](https://github.com/rcedgar/muscle) 3 or 5, [MAFFT](https://mafft.cbrc.jp), [Clustal Omega](http://www.clustal.org/omega/) | `conda install -c bioconda muscle mafft clustalo` |
| `ml` trees | [PhyML](https://github.com/stephaneguindon/phyml) | `conda install -c bioconda phyml` |

NCBI BLAST is only needed if you have no BLAST results yet; it runs remotely at
NCBI and requires an e-mail address (NCBI's policy):

```bash
export NCBI_EMAIL=you@example.org
export NCBI_API_KEY=...        # optional, allows more requests per second
```

Nothing is stored in the repository; never commit these values.

## Quick start

Four small example genes (with their BLAST results) are in `examples/`.

```bash
# One unattended simulation, reproducible with --seed.
repliclade --seed 1 run examples/AGP.fasta --tree-method nj

# The same, answering every question interactively (type examples/AGP.fasta when asked).
repliclade

# 50 simulated families; compare four methods on identical data.
repliclade --seed 1 benchmark examples/AGP.fasta -n 50 --methods nj upgma parsimony ml

# Re-score the trees of a finished run.
repliclade score results/AGP_20260101-120000
```

Inputs are looked up relative to the current directory, then `--workdir` (default
`$REPLICLADE_HOME`, else the current directory). BLAST results are expected next
to the FASTA file as `<name>.fasta.xml`; if they are missing, BLAST is run for you.

### Commands

| Command | What it does |
|---|---|
| `repliclade` | One interactive run; asks for every setting and offers to rerun. |
| `repliclade run INPUT` | One unattended run configured by flags (below). |
| `repliclade benchmark INPUT -n N` | N replicates, every `--methods` method scored on the same sequences; writes `benchmark.csv`, `summary.csv`. |
| `repliclade score RUN_DIR…` | Robinson–Foulds distance between each `inferred_*.nwk` and `true_tree.nwk`. |

Options accepted before or after the command: `--workdir`, `--seed`,
`--aligner {muscle,mafft,clustalo}`, `--no-realign`. `--no-realign` builds trees
from the true alignment instead of re-aligning the simulated sequences, which
separates tree-building error from alignment error.

### Simulation settings (`run` and `benchmark`)

| Flag | Default | Meaning |
|---|---|---|
| `--mu` | 1e-5 | substitutions per site **per generation**. Time is compressed (real rates are ~1e-8), so only ratios matter. |
| `--generations` / `--years` + `--years-per-generation` | estimated time to the common ancestor | run length |
| `--model` | hasegawa | forward model: `jukescantor`, `kimura`, `felsenstein`, `hasegawa` |
| `--kappa` | 3.0 | transition/transversion rate ratio (kimura, hasegawa) |
| `--rho-dup`, `--rho-ext` | 1.0, 1.0 | duplication and loss rates as multiples of `mu` (see below) |
| `--alpha`, `--pinvar` / `--no-rate-variation` | 0.5, 0 | gamma shape and invariant fraction for rate variation among sites |
| `--min-extant` | 3 | repeat the simulation until this many genes survive |
| `--theta-method`, `--coalescent-model` | watterson, hasegawa | ancestor inference |
| `--tree-method`, `--distance` | nj, jc69 | tree building (`distance` applies to nj/upgma: `identity`, `jc69`, `k2p`) |

**Duplication and loss rates** are expressed relative to the mutation rate:
events per gene per generation = ρ × μ. A run of G generations therefore has about
ρ·μ·G events per gene — ρ times the expected substitutions per site. Gene families
gain and lose genes at about 10⁻³–10⁻² events per gene per million years while a
site substitutes at about 2×10⁻³ per million years in mammals, i.e. ρ of order 1;
equal rates keep family size stable. The interactive prompt prints the expected
number of events and substitutions before you commit. Real families typically span
0.1–0.5 substitutions per site.

## Output

Each run writes into its own folder, `<workdir>/results/<name>_<timestamp>/`:

| File | Content |
|---|---|
| `homologs.fasta`, `homologs_aligned.fasta` | BLAST hits and their alignment |
| `ancestor.fasta` | the inferred ancestral sequence |
| `events.json` | every duplication and loss, with time and sequence |
| `simulated_sequences.fasta`, `simulated_aligned.fasta` | the surviving genes (and their re-alignment) |
| `inferred_<method>.nwk` | the reconstructed tree |
| `true_tree.nwk` | the true tree of the surviving genes, leaves named like the sequences; branch lengths in generations |
| `parameters.json` | every setting, the random seed, estimated θ/Ne, program version |

Any run can be repeated exactly with `--seed` (a random seed is drawn and
recorded if you give none). Benchmarks write `benchmark.csv` (one row per
replicate and method: Robinson–Foulds distance, normalised distance, fraction of
true splits recovered, runtime), `summary.csv` and, with `--save-trees`, every tree.

## What is and isn't modelled

Modelled: nucleotide substitution (JC69, K80, F81, HKY85) with gamma and
invariant-site rate variation; gene duplication and loss as a linear birth–death
process; a sampled ancestor from a coalescent with a posterior-sampled sequence at
each merge; re-alignment and tree reconstruction.

**Not** modelled, so keep these in mind when interpreting results:

* **Indels.** Simulated sequences have no insertions or deletions, so the true
  alignment is trivial; alignment error in a benchmark comes only from the aligner.
* Codon structure, selection, recombination and gene conversion; duplicates evolve
  exactly like their parent (no neofunctionalisation or pseudogenisation).
* Only surviving genes are sampled, as in real data; extinct genes are pruned from
  the true tree.
* The coalescent step treats the aligned homologs as a sample from one population,
  as the original thesis did; read *Ne* and the coalescence time as scale
  parameters, not as demography.
* Ancestor inference does not model rate variation among sites.
* In a simulation under a strict clock, UPGMA has an inherent advantage because
  the true tree is ultrametric.

## Development

```bash
pip install -e ".[dev]"
pytest
```

The tests cover the models against closed-form results, the simulator's
invariants and statistics, the estimators, tree scoring, the CLI and the whole
pipeline. `tests/test_real_tools.py` runs the real aligners and PhyML when they are
installed (and is skipped otherwise); without them, aligners are exercised with
stand-in executables that reject any command line the real tool would not accept.
Verified with MUSCLE 3.8.1551, MAFFT 7.490, Clustal Omega 1.2.4 and PhyML 3.0; the
MUSCLE 5 command line is only covered by a stand-in so far.

The motif-finding algorithms in `repliclade/util/motifs.py` (exhaustive,
branch-and-bound, CONSENSUS-style beam search, hill climbing, Gibbs sampling) are
standalone and not used by the pipeline yet.

The state of the code at the time of the thesis is tagged `legacy-thesis`;
`ReplicladeResultsParser/` is the old analysis script for that version's output
(`repliclade score` and `repliclade benchmark` replace it).

## References

Methods implemented here are cited in the docstrings of the modules that use them
(`util/evolve.py`, `sim/engine.py`, `sim/ancestor.py`, `util/evol_tree.py`,
`util/tools.py`, `util/treecompare.py`, `util/motifs.py`), including Jukes & Cantor
(1969), Kimura (1980), Felsenstein (1981), Hasegawa, Kishino & Yano (1985), Yang
(1994), Kingman (1982), Watterson (1975), Fay & Wu (2000), Hahn et al. (2005),
Saitou & Nei (1987), Guindon et al. (2010) and Robinson & Foulds (1981).
