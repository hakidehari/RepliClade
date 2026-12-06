# CLAUDE.md

This file provides guidance to Claude Code (claude.ai/code) when working with code in this repository.

## What this is

RepliClade simulates gene-family evolution (substitutions, duplications, losses) from a real gene and benchmarks tree-reconstruction methods against the true history. It began as a Master's thesis (tag `legacy-thesis` marks the original code) and was since refactored. `README.md` documents usage, the scientific model and its limitations; read it first for the "why".

## Commands

- Setup: `python -m venv .venv && .venv/bin/pip install -e ".[dev]"` (Python ≥ 3.9; Biopython, NumPy, SciPy).
- Tests: `.venv/bin/python -m pytest -q` (≈200 tests, ~15 s). One test: `pytest tests/test_engine.py::test_gene_tree_is_a_correct_bifurcating_history -q`. Add `-W error::RuntimeWarning` to catch numerical warnings (the suite is clean under it).
- Run: `repliclade` (interactive), `repliclade run FASTA [flags]`, `repliclade benchmark FASTA -n N --methods …`, `repliclade score RUN_DIR…`; `python -m repliclade` is equivalent. No linter/CI is configured.
- External programs are **not bundled**: aligners (`muscle`/`mafft`/`clustalo`) and `phyml` are found on `PATH` or via `REPLICLADE_<NAME>`. Tests that need a real PhyML use the `real_phyml` fixture (PATH, else the old binary under the untracked `filesystem/` folder, else skip); aligners are tested two ways: stand-in executables from the `stub_tools` fixture (`tests/conftest.py`, which reject command lines a real tool would not accept, and cover both the MUSCLE 3 and MUSCLE 5 dialects), and `tests/test_real_tools.py`, which uses the real programs when installed and skips otherwise. Verified against real MUSCLE 3.8.1551 and 5.3, MAFFT 7.490, Clustal Omega 1.2.4 and PhyML 3.0 (2012); MUSCLE 5.3 (`-align/-output`) and 3.8 (`-in/-out`) are both verified against the real binaries.

## Architecture

Flow (`sim/simulator.py: Simulator.run_simulation`): read BLAST hits → `util/tools.align` → `sim/ancestor` (estimate θ/Ne, coalescent ancestor) → `sim/engine` (forward simulation) → optional re-alignment → `util/evol_tree.build_tree` → `util/treecompare` → files in a per-run folder.

- **`sim/engine.py`** is pure (no I/O, prompts or printing): `simulate(ancestor, SimulationParams, rng)` / `simulate_conditioned(..., min_extant)` → `SimulationResult` (lineages, events, `true_tree` budding topology, `gene_tree`, `extant_gene_tree` = the true tree to compare against, `site_rates`). It is a continuous-time Gillespie process: a lineage is only evolved (one jump of `dt` generations) when an event touches it, so cost scales with events, not generations. Duplication/extinction rates are `rho * mu`; the last survivor never goes extinct; `max_lineages` guards runaway growth (`SimulationTooLarge`).
- **`util/evolve.py`**: one `SubstitutionModel` (rate matrix → `P(dt)=exp(Q dt)` by eigendecomposition, cached per `dt`); `JukesCantor/Kimura/Felsenstein/HKY85` are thin parameterisations; `make_model(name, mu, seq, kappa, rng, site_rates)`. Models hold no clock, so instances can be shared. `RateVariation` draws per-site rates (discrete gamma + invariant). Two exact samplers (sparse and dense) pick by expected number of changes. Name aliases: `kimura`, `jukescantor`, `felsenstein`, `hasegawa`.
- **`sim/ancestor.py`**: Watterson/Fay–Wu θ **per site** (`Ne = θ/(4μ)`), Kingman coalescent, parent sequences sampled from their exact posterior given two children. Columns with gaps/ambiguity are dropped for the estimators (complete deletion).
- **`sim/config.py`**: `PipelineConfig` plus two `Answers` providers (`PromptAnswers`, `ConfigAnswers`). The pipeline asks an `Answers` object for each setting at the moment it is needed (some defaults depend on earlier results), so interactive and unattended runs share one code path. New settings go in `PipelineConfig`, `Answers`, both providers, `util/prompts.py` and the CLI.
- **`sim/benchmark.py`**: replicates (`SeedSequence(seed).spawn`), same simulated sequences for every tree method, Robinson–Foulds scoring, CSV output.
- **`util/tools.py`**: subprocess wrappers; `align()` renames sequences to neutral ids and validates the output (all sequences back, equal length, residues unchanged); `phyml_tree()` runs in a temp dir. **`util/evol_tree.py`**: `build_tree(records, method, distance)` for nj/upgma/parsimony/ml; **`util/treecompare.py`**: RF distance on unrooted splits.
- **`settings/workspace.py`**: `Workspace` (root = `--workdir` / `$REPLICLADE_HOME` / cwd, resolved at call time) and `RunDirectory` (one folder per run under `<root>/results/`).
- **`util/motifs.py`**: standalone motif finders (exhaustive, branch & bound, beam CONSENSUS, hill climbing, Gibbs); not used by the pipeline.
- **`util/genbank_connector.py`**: NCBI via `NCBI_EMAIL`/`NCBI_API_KEY` env vars only.

## Conventions and gotchas

- Everything stochastic takes an `rng` (numpy Generator or int seed); never use the global `random`/`np.random`. The CLI always records the seed in `parameters.json`. Tests that share a seed between generating data and a model's rng can correlate their streams — use distinct seeds/streams (see `random_seq` in `tests/test_evolve.py`).
- `mu` is expected substitutions **per site per generation** and is scaled up relative to real life; duplication/loss rates are meant as multiples of it (`rho`).
- Only extant genes are written and compared; extinct genes appear in `events.json` and the full `gene_tree` only.
- Citations live in module/function docstrings; `REFERENCES.md` lists them with where each is used and how it was checked (journal references against Crossref/PubMed on 2026-12-05; Sokal & Michener 1958 unconfirmed). Do not cite book chapter/section numbers unless verified — none are cited now. When adding a method, cite it in the docstring and add it to `REFERENCES.md`.
- Untracked-but-present local data: `filesystem/` (thesis outputs, old binaries) and `config/` (old credentials file) are gitignored; do not re-add them. `ReplicladeResultsParser/` is the legacy analysis script, superseded by `repliclade score`/`benchmark`, kept for reference.
- Do not commit unless asked.
