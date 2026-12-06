"""
Inference of the ancestral sequence of a set of aligned homologs.

Two steps, both pure functions (no prompts, printing or files):

1. ``estimate_population``: from the alignment, estimate the population-scale
   mutation parameter theta = 4 * Ne * mu (per site) and hence the effective
   population size Ne and the expected time to the most recent common ancestor.

2. ``infer_ancestor``: simulate a Kingman coalescent over the sequences and, at
   every coalescence, sample the parent sequence from its exact posterior given
   its two children under the chosen substitution model.

References
----------
Kingman, J. F. C. (1982). The coalescent. Stochastic Processes and their
    Applications 13:235-248.  (Waiting times and the pair chosen at each event.)
Watterson, G. A. (1975). On the number of segregating sites in genetical models
    without recombination. Theoretical Population Biology 7:256-276.
Fay, J. C. & Wu, C.-I. (2000). Hitchhiking under positive Darwinian selection.
    Genetics 155:1405-1413.  (The theta_H estimator.)
Felsenstein, J. (1981). Evolutionary trees from DNA sequences: a maximum
    likelihood approach. Journal of Molecular Evolution 17:368-376.  (The pruning
    recursion: the likelihood of an interior node's state given its descendants,
    which is the posterior used below.)
Yang, Z. (2006). Computational Molecular Evolution. Oxford University Press.
    (The chapter "Maximum likelihood methods" covers reconstruction of ancestral
    states.)
"""
from dataclasses import dataclass
from typing import List, Optional

import numpy as np

from repliclade.util.evolve import _DECODE, _LUT, as_rng, make_model

METHODS = ("watterson", "faywu")


@dataclass
class PopulationEstimate:
    method: str
    n_sequences: int
    sites_used: int  # alignment columns with an A/C/G/T in every sequence
    segregating_sites: int
    theta_per_site: float  # 4 * Ne * mu
    mu: float  # per site per generation
    ne: float
    tmrca: float  # expected generations to the MRCA, 4 * Ne * (1 - 1/n)


@dataclass
class AncestorInference:
    sequence: str  # the inferred ancestor, gap-free
    tmrca: float  # generations to the MRCA in the simulated coalescent
    coalescence_times: List[float]  # cumulative time of each of the n-1 events


# --------------------------------------------------------------- estimators


def _complete_columns(seqs):
    """Alignment columns in which every sequence has A, C, G or T.

    Gaps and ambiguity codes are treated as missing and the whole column is
    dropped ("complete deletion"), which keeps the sample size n constant
    across the columns used by the estimators below.  Returns an
    (n_sequences, n_columns) array of base codes 0-3.
    """
    lengths = {len(s) for s in seqs}
    if len(lengths) != 1:
        raise ValueError("sequences must be aligned (equal length)")
    raw = np.array([np.frombuffer(s.upper().encode("latin-1"), np.uint8) for s in seqs])
    codes = _LUT[raw]
    return codes[:, (codes < 4).all(axis=0)]


def _column_counts(codes):
    """(4, n_columns): how many sequences have each base in each column."""
    return np.stack([(codes == b).sum(axis=0) for b in range(4)])


def count_segregating_sites(seqs, major_allele_cutoff=1.0):
    """
    Number of variable columns (S).

    A column is variable when its most common base has frequency strictly below
    ``major_allele_cutoff``.  The default of 1.0 is the textbook definition (any
    column with more than one base).  Earlier RepliClade versions used 0.7
    (Watterson) and 0.9 (Fay & Wu), which ignores variation present in fewer than
    30% / 10% of the sequences.
    """
    codes = _complete_columns(seqs)
    n = codes.shape[0]
    major = _column_counts(codes).max(axis=0)
    return int((major / n < major_allele_cutoff).sum())


def watterson_theta_per_site(seqs, major_allele_cutoff=1.0):
    """theta_W = S / (a_n * L) with a_n = sum_{i=1}^{n-1} 1/i  (Watterson 1975)."""
    codes = _complete_columns(seqs)
    n, sites = codes.shape
    if sites == 0:
        raise ValueError("no alignment column is free of gaps/ambiguity codes")
    a_n = sum(1.0 / i for i in range(1, n))
    s = count_segregating_sites(seqs, major_allele_cutoff)
    return s / a_n / sites


def fay_wu_theta_h_per_site(seqs):
    """
    theta_H = sum_i i^2 * xi_i / C(n, 2) / L  (Fay & Wu 2000), where xi_i is the
    number of sites at which the derived base is present in i sequences.

    Fay & Wu polarise sites with an outgroup.  RepliClade has none, so the
    ancestral base of each column is taken to be the most common one: this
    estimator is therefore only an approximation, and can only count derived
    alleles present in at most half of the sequences.
    """
    codes = _complete_columns(seqs)
    n, sites = codes.shape
    if sites == 0:
        raise ValueError("no alignment column is free of gaps/ambiguity codes")
    counts = _column_counts(codes)
    ancestral = counts.argmax(axis=0)
    total = 0.0
    for col in range(sites):
        for base in range(4):
            if base != ancestral[col] and counts[base, col] > 0:
                total += counts[base, col] ** 2
    return total / (n * (n - 1) / 2) / sites


def estimate_population(seqs, mu, method="watterson", major_allele_cutoff=1.0):
    """
    Estimates Ne and the expected TMRCA of ``seqs`` (an alignment).

    mu: substitutions per site per generation.  theta is per site so that
    Ne = theta / (4 * mu) pairs a per-site theta with a per-site mu.

    Both estimators treat the aligned homologs as a sample from one randomly mating
    diploid population, which is how the original thesis used them; for homologs
    from different species read Ne and the coalescence time as scale parameters
    rather than as demography.  Alignment columns containing a gap or ambiguity code
    are dropped (complete deletion), so n is the same for every column used.
    """
    if method not in METHODS:
        raise ValueError(f"method must be one of {METHODS}")
    if mu <= 0:
        raise ValueError("mu must be positive")
    n = len(seqs)
    if n < 2:
        raise ValueError("need at least two sequences")
    sites = _complete_columns(seqs).shape[1]
    if method == "watterson":
        theta = watterson_theta_per_site(seqs, major_allele_cutoff)
    else:
        theta = fay_wu_theta_h_per_site(seqs)
    ne = theta / (4.0 * mu)
    # E[T_MRCA] = sum_{k=2}^{n} 2Ne / C(k, 2) = 4 Ne (1 - 1/n)  (Kingman 1982)
    tmrca = sum(4.0 * ne / (k * (k - 1)) for k in range(2, n + 1))
    return PopulationEstimate(
        method,
        n,
        sites,
        count_segregating_sites(seqs, major_allele_cutoff),
        theta,
        mu,
        ne,
        tmrca,
    )


# ---------------------------------------------------------------- ancestor


def _sample_parent(codes_a, codes_b, t_a, t_b, model, rng):
    """
    Samples the parent sequence of two child sequences, site by site.

    For a site with child bases a and b, the parent base x has posterior
        P(x | a, b)  proportional to  pi_x * P_xa(t_a) * P_xb(t_b)
    where P(t) is the model's transition matrix and t_a, t_b the branch lengths
    (Felsenstein 2004, ch. 16).  A site that is a gap in one child is informed by
    the other child alone; a site that is a gap in both stays a gap.
    """
    n = codes_a.size
    out = np.full(n, 255, dtype=np.uint8)
    pi = model.freqs
    pa = model.transition_matrix(t_a)
    pb = model.transition_matrix(t_b)

    a_ok, b_ok = codes_a < 4, codes_b < 4
    w = np.tile(pi, (n, 1))
    w[a_ok] *= pa[:, codes_a[a_ok]].T
    w[b_ok] *= pb[:, codes_b[b_ok]].T

    sites = np.flatnonzero(a_ok | b_ok)
    w = w[sites]
    total = w.sum(axis=1)
    # Zero total weight only happens at t == 0 when the two children disagree.
    bad = total <= 0
    if bad.any():
        pick = np.where(
            rng.random(bad.sum()) < 0.5, codes_a[sites][bad], codes_b[sites][bad]
        )
        w[bad] = 0.0
        w[bad, pick] = 1.0
        total = w.sum(axis=1)
    cum = np.cumsum(w / total[:, None], axis=1)[:, :3]
    out[sites] = (rng.random(sites.size)[:, None] >= cum).sum(axis=1)
    return out


def infer_ancestor(seqs, ne, mu, model="hasegawa", kappa=None, rng=None):
    """
    Infers the common ancestor of the aligned sequences ``seqs``.

    Simulates a Kingman coalescent (Kingman 1982) for ``len(seqs)`` sequences with
    effective size ``ne``: with k lineages the next coalescence happens after an
    exponential waiting time with rate C(k, 2) / (2 * ne) per generation (a
    diploid population of size ne has 2 * ne gene copies, the convention behind
    theta = 4 * ne * mu), and the pair that merges is uniform among the C(k, 2)
    pairs.  Each merge replaces the
    pair by a parent sampled from its posterior (see ``_sample_parent``) under
    ``model`` with per-site rate ``mu``.  Columns that remain gaps in the final
    ancestor are removed.

    Returns an AncestorInference.
    """
    if len(seqs) < 2:
        raise ValueError("need at least two sequences")
    rng = as_rng(rng)
    pooled = "".join(seqs)  # base frequencies of the pooled alignment
    kwargs = {} if kappa is None else {"kappa": kappa}
    sub_model = make_model(model, mu, seq=pooled, rng=rng, **kwargs)

    lengths = {len(s) for s in seqs}
    if len(lengths) != 1:
        raise ValueError("sequences must be aligned (equal length)")

    pool = [
        [_LUT[np.frombuffer(s.upper().encode("latin-1"), np.uint8)], 0.0] for s in seqs
    ]  # [codes, time the lineage was created (0 = a leaf)]
    now = 0.0
    times = []
    while len(pool) > 1:
        k = len(pool)
        if ne > 0:
            now += rng.exponential(2.0 * ne / (k * (k - 1) / 2))
        i, j = rng.choice(k, size=2, replace=False)
        (codes_a, born_a), (codes_b, born_b) = pool[i], pool[j]
        parent = _sample_parent(
            codes_a, codes_b, now - born_a, now - born_b, sub_model, rng
        )
        pool = [p for idx, p in enumerate(pool) if idx not in (i, j)]
        pool.append([parent, now])
        times.append(now)

    final = pool[0][0]
    final = final[final < 4]
    return AncestorInference(_DECODE[final].tobytes().decode(), now, times)
