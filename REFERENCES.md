# References

Every method RepliClade implements is cited where it is implemented (module and
function docstrings).  This file collects the references, says where each is used,
and records how it was checked.

**Verification (2026-12-05).** Each journal reference was looked up in the Crossref
API and/or PubMed and compared with the code on title, first author, year, journal,
volume and pages. "Crossref" / "PubMed" below means all of those matched. This
checks that the *citation* is correct; it does not check that the cited paper says
exactly what the code comment attributes to it, so read the original before relying
on a specific claim.

Not independently confirmed: **Sokal & Michener 1958** (the *University of Kansas
Science Bulletin* is not indexed by either service; the volume and pages are the
standard citation). Books were checked only for title, author, publisher and year
(Open Library); no chapter or section numbers are cited, because those could not
be checked.

| Reference | Used for | Where | Checked |
|---|---|---|---|
| Altschul, S. F. et al. (1990). Basic local alignment search tool. *J. Mol. Biol.* 215:403–410 | BLAST | `util/genbank_connector.py` | Crossref |
| Capra, J. A. & Singh, M. (2007). Predicting functionally important residues from sequence conservation. *Bioinformatics* 23:1875–1882 | column entropy as conservation score | `util/seq_util.py` | Crossref |
| Cock, P. J. A. et al. (2009). Biopython. *Bioinformatics* 25:1422–1423 | sequence/tree objects, NJ, UPGMA, parsimony search | `util/tools.py`, `util/evol_tree.py` | Crossref |
| De Bie, T., Cristianini, N., Demuth, J. P. & Hahn, M. W. (2006). CAFE. *Bioinformatics* 22:1269–1271 | birth–death model of gene-family size, equal rates | `sim/engine.py`, constants | Crossref |
| Edgar, R. C. (2004). MUSCLE. *Nucleic Acids Res.* 32:1792–1797 | aligner | `util/tools.py` | Crossref |
| Edgar, R. C. (2022). Muscle5. *Nat. Commun.* 13:6968 | aligner (version 5) | `util/tools.py` | Crossref |
| Fay, J. C. & Wu, C.-I. (2000). Hitchhiking under positive Darwinian selection. *Genetics* 155:1405–1413 | θ_H estimator | `sim/ancestor.py` | Crossref |
| Felsenstein, J. (1981). Evolutionary trees from DNA sequences. *J. Mol. Evol.* 17:368–376 | F81 model; pruning recursion behind the ancestor posterior | `util/evolve.py`, `sim/ancestor.py` | Crossref |
| Fitch, W. M. (1971). Toward defining the course of evolution. *Syst. Zool.* 20:406–416 | parsimony scoring | `util/evol_tree.py` | Crossref (first page only in the record) |
| Gillespie, D. T. (1977). Exact stochastic simulation of coupled chemical reactions. *J. Phys. Chem.* 81:2340–2361 | exact event times in the simulator | `sim/engine.py` | Crossref |
| Gu, X., Fu, Y.-X. & Li, W.-H. (1995). Maximum likelihood estimation of the heterogeneity of substitution rate among nucleotide sites. *Mol. Biol. Evol.* 12:546–557 | invariant sites + gamma | `util/evolve.py` | PubMed |
| Guindon, S. & Gascuel, O. (2003). A simple, fast, and accurate algorithm to estimate large phylogenies by maximum likelihood. *Syst. Biol.* 52:696–704 | PhyML | `util/tools.py` | Crossref |
| Guindon, S. et al. (2010). PhyML 3.0. *Syst. Biol.* 59:307–321 | PhyML | `util/tools.py`, `util/evol_tree.py` | Crossref |
| Hahn, M. W., De Bie, T., Stajich, J. E., Nguyen, C. & Cristianini, N. (2005). Estimating the tempo and mode of gene family evolution. *Genome Res.* 15:1153–1160 | empirical duplication/loss rates | `sim/engine.py`, constants | Crossref |
| Hasegawa, M., Kishino, H. & Yano, T. (1985). Dating of the human-ape splitting. *J. Mol. Evol.* 22:160–174 | HKY85 model | `util/evolve.py` | Crossref |
| Hertz, G. Z. & Stormo, G. D. (1999). Identifying DNA and protein patterns with statistically significant alignments of multiple sequences. *Bioinformatics* 15:563–577 | CONSENSUS motif search | `util/motifs.py` | Crossref |
| Jones, N. C. & Pevzner, P. A. (2004). *An Introduction to Bioinformatics Algorithms*. MIT Press | branch and bound, Gibbs sampling | `util/motifs.py` | Open Library (book) |
| Jukes, T. H. & Cantor, C. R. (1969). Evolution of protein molecules. In *Mammalian Protein Metabolism*, pp. 21–132. Academic Press | JC69 model and distance | `util/evolve.py`, `util/evol_tree.py` | Crossref (book chapter) |
| Katoh, K. & Standley, D. M. (2013). MAFFT version 7. *Mol. Biol. Evol.* 30:772–780 | aligner | `util/tools.py` | Crossref |
| Kimura, M. (1980). A simple method for estimating evolutionary rates of base substitutions. *J. Mol. Evol.* 16:111–120 | K80 model and distance | `util/evolve.py`, `util/evol_tree.py` | Crossref |
| Kingman, J. F. C. (1982). The coalescent. *Stoch. Proc. Appl.* 13:235–248 | coalescent waiting times | `sim/ancestor.py` | Crossref |
| Kong, A. et al. (2012). Rate of de novo mutations and the importance of father's age to disease risk. *Nature* 488:471–475 | real per-generation mutation rate (~1.2×10⁻⁸) | constants | Crossref |
| Kuhner, M. K. & Felsenstein, J. (1994). A simulation comparison of phylogeny algorithms under equal and unequal evolutionary rates. *Mol. Biol. Evol.* 11:459–468 | simulation-based method comparison | `sim/benchmark.py` | PubMed |
| Lawrence, C. E. et al. (1993). Detecting subtle sequence signals: a Gibbs sampling strategy for multiple alignment. *Science* 262:208–214 | Gibbs motif sampler | `util/motifs.py` | Crossref |
| Lewis, P. A. W. & Shedler, G. S. (1979). Simulation of nonhomogeneous Poisson processes by thinning. *Naval Res. Logist. Quart.* 26:403–413 | exact sparse sampler | `util/evolve.py` | Crossref |
| Lynch, M. & Conery, J. S. (2000). The evolutionary fate and consequences of duplicate genes. *Science* 290:1151–1155 | empirical duplication rates | `sim/engine.py`, constants | Crossref |
| Moler, C. & Van Loan, C. (2003). Nineteen dubious ways to compute the exponential of a matrix. *SIAM Rev.* 45:3–49 | matrix exponential | `util/evolve.py` | Crossref |
| Nee, S., May, R. M. & Harvey, P. H. (1994). The reconstructed evolutionary process. *Phil. Trans. R. Soc. B* 344:305–311 | tree of surviving lineages | `sim/engine.py` | Crossref |
| Robinson, D. F. & Foulds, L. R. (1981). Comparison of phylogenetic trees. *Math. Biosci.* 53:131–147 | tree distance | `util/treecompare.py` | Crossref |
| Saitou, N. & Nei, M. (1987). The neighbor-joining method. *Mol. Biol. Evol.* 4:406–425 | NJ | `util/evol_tree.py` | PubMed |
| Shannon, C. E. (1948). A mathematical theory of communication. *Bell Syst. Tech. J.* 27:379–423 | entropy | `util/seq_util.py` | Crossref |
| Sievers, F. et al. (2011). Clustal Omega. *Mol. Syst. Biol.* 7:539 | aligner | `util/tools.py` | PubMed |
| Sokal, R. R. & Michener, C. D. (1958). A statistical method for evaluating systematic relationships. *Univ. Kansas Sci. Bull.* 38:1409–1438 | UPGMA | `util/evol_tree.py` | **not confirmed** |
| Stormo, G. D. & Hartzell, G. W. (1989). Identifying protein-binding sites from unaligned DNA fragments. *PNAS* 86:1183–1187 | CONSENSUS | `util/motifs.py` | Crossref |
| Talevich, E. et al. (2012). Bio.Phylo. *BMC Bioinformatics* 13:209 | tree objects | `util/tools.py`, `util/evol_tree.py` | Crossref |
| Watterson, G. A. (1975). On the number of segregating sites in genetical models without recombination. *Theor. Popul. Biol.* 7:256–276 | θ_W estimator | `sim/ancestor.py` | Crossref |
| Yang, Z. (1994). Maximum likelihood phylogenetic estimation from DNA sequences with variable rates over sites. *J. Mol. Evol.* 39:306–314 | discrete gamma rates | `util/evolve.py`, `sim/engine.py` | Crossref; the code also reproduces the values tabulated in the paper (α=0.5: 0.0334, 0.2519, 0.8203, 2.8944) |
| Yang, Z. (1996). Among-site rate variation and its impact on phylogenetic analyses. *Trends Ecol. Evol.* 11:367–372 | typical gamma shape values | `util/evolve.py`, constants | Crossref |
| Yang, Z. (2006). *Computational Molecular Evolution*. Oxford University Press | models, ancestral reconstruction | `util/evolve.py`, `sim/ancestor.py` | Open Library (book) |

## Tool versions

External programs are cited above; the versions the code was actually run against
are MUSCLE 3.8.1551 and 5.3, MAFFT 7.490, Clustal Omega 1.2.4 and PhyML 3.0
(2012). The MUSCLE 5.3 binary was fetched from the official release page
(github.com/rcedgar/muscle) and GitHub publishes no checksum for it.
