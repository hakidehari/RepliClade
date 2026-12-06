# Literature check (2026-12-05)

Purpose: before building towards a methods paper, find out what already exists so the
contribution is aimed at a real gap.

**How this was done, and its limits.** Targeted web searches (reading abstracts and
snippets, not full papers) plus Crossref/PubMed look-ups of each reference below
(title, authors, venue, volume, pages, year all matched, unless noted). It is **not** a
systematic review. "I did not find X" means "not found in a handful of searches", not
"X does not exist". Repeat with Google Scholar, bioRxiv/arXiv and citation chasing
(who cites AsymmeTree, ZOMBI, GeneRax, Phyloformer) before submitting anything.

## What already exists

### Simulators of gene-family history
| Tool | Reference | Relevant capabilities |
|---|---|---|
| ALF | Dalquen et al. 2012, *Mol. Biol. Evol.* 29:1115–1123 | genome-level duplication, loss, LGT, rearrangements; nucleotide, codon and amino-acid substitution with indels |
| Zombi | Davín et al. 2020, *Bioinformatics* 36:1286–1288 | species tree → genomes → sequences; keeps dead lineages; event log per family |
| SimPhy | Mallo et al. 2016, *Syst. Biol.* 65:334–344 | gene/locus/species trees: duplication, loss, transfer, ILS, gene conversion; partitioned codon alignments |
| AsymmeTree | Schaller, Hellmuth & Stadler 2022, *Software* 1:276–298 | Python; **asymmetric divergence of paralogs after duplication** (neo-/subfunctionalisation); indels, rate heterogeneity |
| AliSim (IQ-TREE) | Ly-Trong et al. 2022, *Mol. Biol. Evol.* 39:msac092 | very fast; indels (INDELible-style length distributions); **can infer tree + model from an input alignment and simulate data with its gap pattern** |
| INDELible | Fletcher & Yang 2009, *Mol. Biol. Evol.* 26:1879–1888 | substitutions + indels; codon models |
| Pyvolve | Spielman & Wilke 2015, *PLOS ONE* 10:e0139047 | Python; nucleotide, amino-acid, codon models |

### Inference for gene families
* **Counts only:** CAFE 5 (Mendes et al. 2020, *Bioinformatics* 36:5516–5518); a Bayesian
  birth–death model (Liu et al. 2011, *BMC Bioinformatics* 12:426).
* **Sequence-aware, likelihood-based:** GeneRax (Morel et al. 2020, *Mol. Biol. Evol.*
  37:2763–2774) and ALE (Szöllősi et al. 2013, *Syst. Biol.* 62:901–912): gene trees
  inferred jointly with a duplication–transfer–loss reconciliation to a *given* species tree.

### Deep learning / simulation-based inference
* Phylogeny from alignments with neural networks trained on simulated data:
  Suvorov et al. 2020 (*Syst. Biol.* 69:221–233, quartets), Zou et al. 2020
  (*Mol. Biol. Evol.* 37:1495–1507), Phyloformer (Nesterenko et al., bioRxiv 2024,
  doi 10.1101/2024.06.17.599404; a likelihood-free posterior follow-up, arXiv 2510.12976).
* Neural posterior estimation for evolutionary parameters: Avecilla et al. 2022
  (*PLOS Biol.* 20:e3001633; copy-number-variant formation rates in yeast adaptation
  experiments). General references: Cranmer et al. 2020 (*PNAS* 117:30055–30062), the
  `sbi` toolkit (Tejero-Cantero et al. 2020, *JOSS* 5:2505).

### Theory relevant to the plan
* **Identifiability.** Louca & Pennell 2020 (*Nature* 580:502–505): trees of extant
  lineages are consistent with an infinite family of birth–death histories; duplication
  and loss rates cannot both be recovered from tree shape alone (a regularisation-based
  response: Morlon et al. 2020, bioRxiv 10.1101/2020.07.03.185074, not read in full).
* **Efficient exact conditioning.** Coalescent point process simulation of reconstructed
  birth–death trees with a fixed number of tips (Lambert & Stadler 2013, *Theor. Popul.
  Biol.* 90:113–128; Stadler 2011, *Syst. Biol.* 60:676–684).
* **Post-duplication evolution.** Duplication–degeneration–complementation (Force et
  al. 1999, *Genetics* 151:1531–1545); asymmetric sequence divergence of duplicates
  (Conant & Wagner 2003, *Genome Res.* 13:2052–2058).

## Assessment

1. **A simulator alone is not a contribution.** ALF, Zombi, SimPhy and AsymmeTree already
   simulate gene families with sequences (some with post-duplication asymmetry and
   indels); AliSim and INDELible cover sequence realism and speed.
2. **"Fit the simulation to your alignment" is partly done** (AliSim, for a single
   family without a duplication/loss process). Extending it to the whole family process
   is incremental.
3. **A plausible gap (unconfirmed):** likelihood-free inference of *duplication/loss
   rates and post-duplication selection regime* from gene-family **sequence data**.
   Searches found NPE/ABC used for adaptation dynamics, population genetics and
   diversification, and ML/Bayesian methods for gene families, but no study combining
   them. A targeted second search (see below) is needed before relying on this.
4. **Main scientific risk: identifiability** (Louca & Pennell). Whatever is inferred
   must come from signal that actually discriminates parameters: sequence-level
   signatures of post-duplication selection, multi-species data with a species tree,
   or informative priors. An honest posterior that is wide for loss rate is a valid,
   publishable outcome; a point estimate that is not identifiable is not.
5. **Benchmark-style results are a safe fallback.** For example: how much do
   asymmetric post-duplication rate shifts, or alignment error with indels, degrade
   tree and reconciliation methods? Such studies have precedent (Kuhner & Felsenstein
   1994 in `REFERENCES.md`) but the specific questions may still be open.

## Searches still to run
* "simulation-based inference" / "approximate Bayesian computation" + "gene family" /
  "duplication" / "paralog" (Google Scholar, bioRxiv, 2023–2026).
* Papers citing AsymmeTree, Zombi, GeneRax, AleRax for rate estimation or benchmarking.
* Benchmarks of DTL reconciliation under model misspecification (asymmetric rates, indels).
* Neural/amortised estimation of duplication and loss rates from gene trees.
