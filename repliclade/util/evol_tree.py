"""
Phylogenetic tree reconstruction from aligned sequences.

All functions take ``records`` = [(name, aligned_sequence), ...] and return a
``Bio.Phylo`` tree whose leaves carry those names.  Nothing reads or writes the
file system (maximum likelihood runs PhyML in a temporary directory).

Methods
-------
nj          neighbour joining (Saitou & Nei 1987); unrooted, no clock assumed
upgma       UPGMA (Sokal & Michener 1958); rooted, assumes a molecular clock
parsimony   maximum parsimony: Fitch (1971) scoring with a nearest-neighbour-
            interchange search (Biopython)
ml          maximum likelihood with PhyML (Guindon et al. 2010)

Distance-based methods can use raw mismatch proportions ("identity") or distances
corrected for multiple substitutions at a site: Jukes-Cantor (1969) or Kimura's
two-parameter model (1980).  Uncorrected distances underestimate long branches
because a site that changed twice looks like it changed once.

Trees are Biopython objects (Cock et al. 2009; Talevich et al. 2012); NJ, UPGMA
and the parsimony search are Biopython's implementations.

References
----------
Cock, P. J. A. et al. (2009). Biopython: freely available Python tools for
    computational molecular biology and bioinformatics. Bioinformatics
    25:1422-1423.
Fitch, W. M. (1971). Toward defining the course of evolution: minimum change for
    a specific tree topology. Systematic Zoology 20:406-416.
Guindon, S. et al. (2010). Systematic Biology 59:307-321.
Jukes, T. H. & Cantor, C. R. (1969). Evolution of protein molecules. In Mammalian
    Protein Metabolism, pp. 21-132. Academic Press.
Kimura, M. (1980). Journal of Molecular Evolution 16:111-120.
Saitou, N. & Nei, M. (1987). The neighbor-joining method: a new method for
    reconstructing phylogenetic trees. Molecular Biology and Evolution 4:406-425.
Sokal, R. R. & Michener, C. D. (1958). A statistical method for evaluating
    systematic relationships. University of Kansas Science Bulletin 38:1409-1438.
Talevich, E. et al. (2012). Bio.Phylo: a unified toolkit for processing,
    analyzing and visualizing phylogenetic trees in Biopython. BMC Bioinformatics
    13:209.
"""
import numpy as np
from Bio.Phylo.TreeConstruction import (
    DistanceMatrix,
    DistanceTreeConstructor,
    NNITreeSearcher,
    ParsimonyScorer,
    ParsimonyTreeConstructor,
)

from repliclade.util.evolve import _LUT
from repliclade.util.tools import _as_alignment, phyml_tree

TREE_METHODS = ("nj", "upgma", "parsimony", "ml")
DISTANCES = ("identity", "jc69", "k2p")

# Saturated pairs (formula argument <= 0, i.e. so diverged that the model has no
# finite distance) get this arbitrary large finite distance so the distance-based
# algorithms can still run.
MAX_DISTANCE = 10.0

_PURINES = (0, 2)  # A, G  (codes in ACGT order)


def _codes(records):
    lengths = {len(seq) for _, seq in records}
    if len(lengths) != 1:
        raise ValueError("sequences must be aligned (equal length)")
    return np.array(
        [_LUT[np.frombuffer(seq.upper().encode("latin-1"), np.uint8)] for _, seq in records]
    )


def pairwise_distance(a, b, method="identity"):
    """
    Distance between two aligned sequences given as base-code arrays (0-3 =
    ACGT, larger = gap/ambiguous).  Columns where either has no A/C/G/T are
    ignored ("pairwise deletion").
    """
    ok = (a < 4) & (b < 4)
    n = int(ok.sum())
    if n == 0:
        return MAX_DISTANCE
    x, y = a[ok], b[ok]
    diff = x != y
    p = diff.mean()
    if method == "identity":
        return float(p)
    if method == "jc69":
        arg = 1.0 - 4.0 * p / 3.0
        return float(-0.75 * np.log(arg)) if arg > 0 else MAX_DISTANCE
    if method == "k2p":
        x_pur, y_pur = np.isin(x, _PURINES), np.isin(y, _PURINES)
        transitions = (diff & (x_pur == y_pur)).mean()
        transversions = (diff & (x_pur != y_pur)).mean()
        a1 = 1.0 - 2.0 * transitions - transversions
        a2 = 1.0 - 2.0 * transversions
        if a1 <= 0 or a2 <= 0:
            return MAX_DISTANCE
        return float(-0.5 * np.log(a1) - 0.25 * np.log(a2))
    raise ValueError(f"unknown distance {method!r}; choose from {DISTANCES}")


def distance_matrix(records, method="identity"):
    """Biopython DistanceMatrix of pairwise distances between ``records``."""
    codes = _codes(records)
    n = len(records)
    lower = [
        [pairwise_distance(codes[i], codes[j], method) for j in range(i)] + [0.0]
        for i in range(n)
    ]
    return DistanceMatrix([name for name, _ in records], lower)


def build_tree(records, method="nj", distance="identity", ml_model="hasegawa", gamma=True):
    """
    Builds a tree from aligned ``records`` with ``method`` (see module docs).

    distance: 'identity', 'jc69' or 'k2p' for nj/upgma.
    ml_model, gamma: substitution model and rate variation for method 'ml'.
    """
    if method not in TREE_METHODS:
        raise ValueError(f"unknown method {method!r}; choose from {TREE_METHODS}")
    if len(records) < 3:
        raise ValueError("need at least three sequences to build a tree")
    names = [name for name, _ in records]
    if len(set(names)) != len(names):
        raise ValueError("sequence names must be unique")

    if method in ("nj", "upgma"):
        constructor = DistanceTreeConstructor()
        dm = distance_matrix(records, distance)
        return constructor.nj(dm) if method == "nj" else constructor.upgma(dm)
    if method == "parsimony":
        searcher = NNITreeSearcher(ParsimonyScorer())
        return ParsimonyTreeConstructor(searcher).build_tree(_as_alignment(records))
    return phyml_tree(records, model=ml_model, gamma=gamma)
