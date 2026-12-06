# Roadmap

Goal: turn RepliClade from a thesis simulator into a tool other biologists use, and
produce a **methods paper with a real, defensible result**. Read `docs/LITERATURE.md`
first: it records what already exists (ALF, Zombi, SimPhy, AsymmeTree, AliSim,
GeneRax, CAFE, neural phylogenetics) and why a plain simulator is not a contribution.

Audiences, all supported through one layered design: **developers** (Python API, data
export), **bioinformaticians** (CLI, config files, reports) and **wet-lab biologists**
(guided setup, HTML report, optional web demo). License: MIT.

## The scientific bet

> *Duplication and loss rates, and the selection regime that follows a duplication,
> can be inferred from gene-family **sequences** by simulation-based inference (SBI),
> with calibrated uncertainty, better than from gene counts or tree shape alone.*

Why this and not "a better simulator": no study doing this was found (unconfirmed,
see literature note), simulation is exactly what SBI needs, and RepliClade's
event-driven engine makes millions of simulations affordable.

**Main risk: identifiability.** Trees of survivors cannot separate duplication from
loss (Louca & Pennell 2020). The bet only pays off if sequences carry the missing
information (e.g. relaxed constraint and branch-length asymmetry after duplication)
or a species tree supplies it. This is tested *first* (Gate A below), cheaply, before
any large investment.

**Fallback result if the bet fails** (still publishable): a benchmark of how
post-duplication asymmetry, indels and alignment error degrade tree and reconciliation
methods, with a tool to run the same check on your own family ("which method should I
trust for this gene family?").

## Phases (effort in focused weeks; rough, not commitments)

### Phase 0 — Foundations (1–2 weeks)
* [x] Core rewrite, tests, docs, citations (done); MIT `LICENSE` added.
* [ ] CI (GitHub Actions): tests on Python 3.9–3.13, Linux/macOS; real-tool tests in a
      job that installs MUSCLE/MAFFT/PhyML via conda.
* [ ] First release: PyPI, then bioconda; `CITATION.cff`; Zenodo DOI per release;
      CHANGELOG; semantic versioning.
* [ ] Docs site (MkDocs or Sphinx) with a tutorial and a Jupyter notebook.
* [ ] Finish the literature check (searches listed in `docs/LITERATURE.md`).

### Phase 1 — Realism that every later phase needs (3–5 weeks)
* [ ] **Indels** (Zipf/geometric length distributions, as in INDELible/AliSim) with the
      **true alignment** recorded; alignment-accuracy metrics (SP/TC scores) and a
      benchmark of alignment → tree error propagation.
* [ ] **Fit the family model to your data:** estimate α, κ, base frequencies, indel
      rate/length from the homolog alignment (PhyML/IQ-TREE or an internal ML), so
      simulations resemble the input. Report a *goodness-of-resemblance* check
      (simulated vs observed summary statistics).
* [ ] **Exact conditioning on family size** by coalescent-point-process simulation
      (Lambert & Stadler 2013; Stadler 2011) replacing rejection sampling, which now
      accepts only ~5% of runs at realistic settings.
* [ ] Property tests (hypothesis) and statistical tests of every new component.

### Phase 2 — Biology that makes inference meaningful (4–6 weeks for 2a; 4–6 more for 2b)

Scope decision (recorded): the species-tree layer covers **duplication, loss,
horizontal transfer and incomplete lineage sorting (multispecies coalescent)**. It is
built in two steps so that the identifiability test is not delayed by features that are
already well covered elsewhere (SimPhy, Zombi).
* [ ] **Codon and amino-acid models**, site-varying ω (dN/dS).
* [ ] **Post-duplication fate:** relaxed constraint (ω shift), neo-/subfunctionalisation
      and pseudogenisation in the spirit of Force et al. 1999 and Conant & Wagner 2003;
      a parameterised model with few, interpretable knobs.
* [ ] **2a — Species-tree layer, duplication and loss:** gene tree embedded in a given
      (or simulated) species tree. Needed to compare with CAFE/GeneRax-style methods and
      to give loss information a time scale. Keep the single-lineage mode.
* [ ] Replace the "coalescent over species homologs" ancestor step with a principled
      alternative (ancestral reconstruction on the species tree) or document it as a
      heuristic prominently.

### Gate A — identifiability pilot (after Phase 2a, ~1 week)
Simulate known (duplication, loss, ω-shift) values, apply a quick amortised estimator on
summary statistics (tree shape, branch asymmetry, dN/dS contrasts, family size), and
measure posterior contraction and coverage. **Proceed** if duplication rate and
selection shift are recoverable with calibrated posteriors (loss rate may stay wide —
report it as such). **Pivot** to the fallback benchmark paper otherwise.

### Phase 2b — Transfer and incomplete lineage sorting (4–6 weeks, after Gate A)
* [ ] **Horizontal gene transfer** (donor/recipient lineages, replacement vs additive),
      recorded in the event log and the true reconciliation.
* [ ] **Incomplete lineage sorting:** multispecies coalescent so gene trees can differ
      from the species tree even without duplication, loss or transfer.
* [ ] Gene conversion is deliberately *not* included yet (SimPhy has it); add only on demand.
* [ ] **Interoperability instead of reimplementation where it is cheaper:** read gene-family
      histories produced by Zombi/SimPhy/AsymmeTree and add RepliClade's sequence
      evolution, alignment and benchmarking on top, so users are not forced to switch tools.
* [ ] Validate each mechanism against the established simulator that implements it
      (matching event-count and tree-shape distributions).
* Caution: transfer and duplication are confounded in gene trees, and ILS adds topological
      noise. Expect the number of parameters that can be inferred to *shrink*; Phase 3
      therefore estimates transfer/ILS rates only if Gate A showed enough signal, and
      otherwise treats them as nuisance parameters or fixes them.

### Phase 3 — Inference engine (4–8 weeks)
* [ ] `repliclade fit`: summary-statistic or learned-embedding **neural posterior
      estimation** (via the `sbi` package) and ABC as a baseline; posterior predictive
      checks against the observed family.
* [ ] **Calibration:** simulation-based calibration and coverage on held-out simulations;
      misspecification tests (simulate with indels/asymmetry the inference model lacks).
* [ ] **Baselines:** CAFE 5 (counts), GeneRax/ALE-style ML (sequence + reconciliation)
      on identical simulated data; real-data case studies on well-studied families
      (e.g. globins, opsins) where the answer is partly known.
* [ ] Export labelled datasets (alignments, true trees, events) in documented formats
      so others can train neural phylogenetics models (Phyloformer-style).

### Phase 4 — Paper and release (3–4 weeks, partly parallel)
* [ ] **Validation against other simulators:** same model, matching site-pattern and
      summary-statistic distributions (Pyvolve, AliSim); published as a notebook.
* [ ] Methods paper (target: *Mol. Biol. Evol.*, *Syst. Biol.* or *Bioinformatics*);
      JOSS tool paper in parallel or after.
* [ ] Reproducibility package: seeds, configs, environment lockfile, data on Zenodo.

## GPU support (optional, never required)

Simulation stays CPU/NumPy: it is event-driven and already fast. GPU helps where work is
dense and batched:
* training neural posterior estimators and learned alignment embeddings (PyTorch,
  via the `sbi` extra);
* optionally, batched substitution along many lineages (JAX/PyTorch backend) if
  profiling in Phase 3 shows simulation, not training, is the bottleneck.

Design: install extras `repliclade[sbi]` (CPU or CUDA PyTorch as the user chooses),
`--device {auto,cpu,cuda,mps}` on `fit`, identical results on CPU (up to floating-point),
and CI on CPU only. No GPU code path may be needed for `run`, `benchmark` or `score`.

## Accessibility

* **Install:** `pip install repliclade`; `conda install -c bioconda repliclade` (pulls
  aligners and PhyML automatically); Docker image for zero-setup use.
* **Guided use:** `repliclade init` writes a commented YAML config from presets
  ("mammalian mitochondrial gene", "bacterial operon"…); every command accepts
  `--config`; the interactive mode stays for first-time users.
* **Output people can read:** `repliclade report` → one HTML page (trees, event timeline,
  parameter table, benchmark figures, the exact command and seed to reproduce it).
* **Interoperability:** NEXUS/PHYLIP/FASTA/Newick; event logs readable by other tools;
  a documented JSON schema for run folders.
* **Scale:** `-j N` parallel benchmarks, resumable runs, progress and ETA.
* **Python API:** documented, typed, stable (`repliclade.api`); notebooks as docs.
* **Optional web demo** (Pyodide, small families only) for people who cannot install.
* **Docs that teach:** a "what do these numbers mean" guide (μ scaling, ρ, Ne), a
  limitations page, and worked examples reproducing figures from the paper.

## What counts as a "real result" (so we know when to stop)

1. The new inference recovers known parameters on held-out simulations with calibrated
   coverage (reported, not asserted).
2. On data with **misspecification** it degrades gracefully and says so.
3. It beats or complements at least one established baseline on a stated criterion.
4. At least one real family where it gives an interpretable, checkable answer.
5. Everything is reproducible from the repository and a Zenodo archive.

If 1–2 fail at Gate A, the fallback benchmark is the paper, and that is a fine outcome.

## Decisions made
* Species-tree depth: duplication, loss, transfer **and** incomplete lineage sorting,
  delivered in two steps (2a before Gate A, 2b after) so the central experiment is not delayed.
* License: MIT. Audience: developers, bioinformaticians and wet-lab biologists, served by
  one layered interface. Goal: a methods paper with a real result. GPU: optional only.

## Decisions still open

* Which real families to use as case studies, and whether to include protein-level data.
* Whether the moonshot — epistasis-aware evolution with protein-language-model fitness
  landscapes — is worth a separate paper after the above; it is high-risk and
  GPU-heavy, so it is deliberately **out of scope** for this roadmap.
