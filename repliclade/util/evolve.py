"""
Nucleotide substitution models.

All four supported models (JC69, K80, F81, HKY85) are special cases of one
continuous-time Markov chain over {A, C, G, T}:

    Q[i, j] = pi[j] * (kappa if i<->j is a transition else 1)      (i != j)

normalised so that the expected number of substitutions per site per unit of
time is exactly ``mu``.  One unit of time is one generation.

                    pi          kappa
    JukesCantor     uniform     1
    Kimura (K80)    uniform     user / DEFAULT_KAPPA
    Felsenstein     from seq    1
    HKY85           from seq    user / DEFAULT_KAPPA

The transition matrix over an interval ``dt`` is P(dt) = exp(Q * dt).  It is
computed once per distinct ``dt`` from an eigendecomposition and cached.  A
model object holds no per-lineage state (no clock), so a single instance can
safely be shared by any number of lineages.

Why this formulation
--------------------
* Using P(dt) = exp(Q dt) instead of repeatedly applying a one-generation
  matrix is exact for any dt (Chapman-Kolmogorov), so a lineage can be advanced
  across thousands of generations in one step.
* Q is reversible with respect to ``pi``, so D^1/2 Q D^-1/2 is symmetric and the
  stable symmetric eigensolver can be used instead of a general matrix
  exponential (Moler & Van Loan 2003; see also the chapter "Models of nucleotide
  substitution" in Yang 2006).
* Real genes do not evolve at one rate at every site.  ``RateVariation`` adds
  the standard "+Gamma" and "+I" extensions (Yang 1994; Gu, Fu & Li 1995).
* Sampling a new base from row ``b`` of P(dt) is an exact draw from the model, not
  an approximation; the sparse sampler below is an exact speed-up of it (Lewis &
  Shedler 1979).

References
----------
Jukes, T. H. & Cantor, C. R. (1969). Evolution of protein molecules. In
    Mammalian Protein Metabolism (H. N. Munro, ed.), pp. 21-132. Academic Press.
Lewis, P. A. W. & Shedler, G. S. (1979). Simulation of nonhomogeneous Poisson
    processes by thinning. Naval Research Logistics Quarterly 26:403-413.
Kimura, M. (1980). A simple method for estimating evolutionary rates of base
    substitutions through comparative studies of nucleotide sequences.
    Journal of Molecular Evolution 16:111-120.
Felsenstein, J. (1981). Evolutionary trees from DNA sequences: a maximum
    likelihood approach. Journal of Molecular Evolution 17:368-376.
Hasegawa, M., Kishino, H. & Yano, T. (1985). Dating of the human-ape splitting
    by a molecular clock of mitochondrial DNA. Journal of Molecular Evolution
    22:160-174.
Yang, Z. (1994). Maximum likelihood phylogenetic estimation from DNA sequences
    with variable rates over sites: approximate methods. Journal of Molecular
    Evolution 39:306-314.
Gu, X., Fu, Y.-X. & Li, W.-H. (1995). Maximum likelihood estimation of the
    heterogeneity of substitution rate among nucleotide sites. Molecular Biology
    and Evolution 12:546-557.
Moler, C. & Van Loan, C. (2003). Nineteen dubious ways to compute the
    exponential of a matrix, twenty-five years later. SIAM Review 45:3-49.
Yang, Z. (2006). Computational Molecular Evolution. Oxford University Press.
"""
from abc import ABC, abstractmethod

import numpy as np

BASES = "ACGT"
# Rate of a transition relative to each individual transversion.  This is the
# default inherited from the original thesis code.  Real estimates of the
# transition/transversion ratio vary a lot between genes and taxa, so estimate it
# from your own data (e.g. with PhyML's `-t e`) when it matters.
DEFAULT_KAPPA = 3.0

_TRANSITION = {("A", "G"), ("G", "A"), ("C", "T"), ("T", "C")}
_LUT = np.full(256, 255, dtype=np.uint8)
for _i, _b in enumerate(BASES):
    _LUT[ord(_b)] = _i
_DECODE = np.frombuffer(BASES.encode(), dtype=np.uint8)


def discrete_gamma_rates(alpha, ncat=4):
    """
    Relative rates of the ``ncat`` equal-probability categories of a gamma
    distribution with shape ``alpha`` and mean 1, using the category *mean* method
    of Yang (1994).  For alpha = 0.5 and 4 categories this gives rates 0.0334,
    0.2519, 0.8203 and 2.8944, the values tabulated in that paper (checked in
    tests/test_evolve.py).  Small alpha means strong rate heterogeneity; as alpha
    grows all rates approach 1.
    """
    from scipy.special import gammainc
    from scipy.stats import gamma

    if alpha <= 0:
        raise ValueError("alpha must be positive")
    if ncat < 1:
        raise ValueError("ncat must be at least 1")
    if ncat == 1:
        return np.ones(1)
    bounds = gamma.ppf(np.arange(1, ncat) / ncat, a=alpha, scale=1.0 / alpha)
    cdf = np.concatenate(([0.0], gammainc(alpha + 1.0, alpha * bounds), [1.0]))
    rates = ncat * np.diff(cdf)
    return rates / rates.mean()


class RateVariation:
    """
    Among-site rate variation: a proportion ``pinvar`` of sites never changes
    (the "+I" model) and the others have rates drawn from a discrete gamma with
    shape ``alpha`` ("+Gamma").  Rates are scaled so the mean over all sites is 1,
    so ``mu`` keeps meaning "expected substitutions per site per generation".

    Typical values: alpha around 0.2-1 for protein-coding genes (Yang 1996,
    Trends in Ecology & Evolution 11:367-372 reviews published estimates).
    """

    def __init__(self, alpha=None, pinvar=0.0, ncat=4):
        if alpha is not None and alpha <= 0:
            raise ValueError("alpha must be positive")
        if not 0.0 <= pinvar < 1.0:
            raise ValueError("pinvar must be in [0, 1)")
        self.alpha, self.pinvar, self.ncat = alpha, float(pinvar), int(ncat)

    def category_rates(self):
        """Distinct relative rates: 0 for the invariant class, then the gamma
        categories (each rescaled by 1 / (1 - pinvar))."""
        if self.alpha is None:
            var = np.ones(1)
        else:
            var = discrete_gamma_rates(self.alpha, self.ncat)
        var = var / (1.0 - self.pinvar)
        return (np.concatenate(([0.0], var)) if self.pinvar > 0 else var)

    def category_probabilities(self):
        k = 1 if self.alpha is None else self.ncat
        var = np.full(k, (1.0 - self.pinvar) / k)
        return np.concatenate(([self.pinvar], var)) if self.pinvar > 0 else var

    def draw(self, n_sites, rng=None):
        """Draws a relative rate for each of ``n_sites`` sites."""
        rng = as_rng(rng)
        rates = self.category_rates()
        return rates[rng.choice(rates.size, size=n_sites, p=self.category_probabilities())]


def as_rng(rng=None):
    """Accepts a numpy Generator, an integer seed, or None (fresh entropy)."""
    if isinstance(rng, np.random.Generator):
        return rng
    return np.random.default_rng(rng)


def base_frequencies(seq):
    """
    Empirical A, C, G, T frequencies of ``seq``.  Gaps and ambiguity codes are
    ignored.  Falls back to uniform for an empty sequence, and adds one pseudo
    count to every base if any base is absent (a zero frequency would make the
    chain reducible).
    """
    counts = np.array([seq.count(b) for b in BASES], dtype=float)
    if counts.sum() == 0:
        return np.full(4, 0.25)
    if (counts == 0).any():
        counts += 1.0
    return counts / counts.sum()


class EvolModel(ABC):
    """Abstract base class for sequence evolution models."""

    @abstractmethod
    def evolve(self, seq, dt=1.0):
        """Returns ``seq`` after ``dt`` generations of substitutions."""


class SubstitutionModel(EvolModel):
    """General time-reversible-family model described in the module docstring."""

    def __init__(self, mu, freqs=None, kappa=1.0, rng=None, site_rates=None):
        if mu < 0:
            raise ValueError("mu must be non-negative")
        if kappa <= 0:
            raise ValueError("kappa must be positive")
        self.mu = float(mu)
        self.kappa = float(kappa)
        self.freqs = (
            np.full(4, 0.25) if freqs is None else np.asarray(freqs, dtype=float)
        )
        if self.freqs.shape != (4,) or (self.freqs <= 0).any():
            raise ValueError("freqs must be four strictly positive numbers")
        self.freqs = self.freqs / self.freqs.sum()
        self.rng = as_rng(rng)
        self._cache = {}
        self._build_eigensystem()
        self._rate_groups = None
        if site_rates is not None:
            self.set_site_rates(site_rates)

    def set_site_rates(self, site_rates):
        """
        Gives every site its own relative rate (see ``RateVariation.draw``).  The
        i-th rate applies to the i-th character of every sequence this model
        evolves, so sequences must keep their length (no indels).  Rates of 0
        make a site invariant.  ``transition_matrix`` still describes a site of
        relative rate 1.
        """
        rates = np.asarray(site_rates, dtype=float)
        if (rates < 0).any():
            raise ValueError("site rates must be non-negative")
        self._n_rate_sites = rates.size
        self._rate_groups = [
            (float(r), np.flatnonzero(rates == r)) for r in np.unique(rates) if r > 0
        ]

    # ------------------------------------------------------------ the maths

    def _build_eigensystem(self):
        pi = self.freqs
        q = np.zeros((4, 4))
        for i, a in enumerate(BASES):
            for j, b in enumerate(BASES):
                if i != j:
                    k = self.kappa if (a, b) in _TRANSITION else 1.0
                    q[i, j] = pi[j] * k
        np.fill_diagonal(q, -q.sum(axis=1))
        q *= self.mu / -(pi * np.diag(q)).sum()  # mu expected subs / site / gen
        self.rate_matrix = q

        # Q is reversible w.r.t. pi, so D^1/2 Q D^-1/2 is symmetric and can be
        # decomposed with the (numerically stable) symmetric eigensolver.
        root = np.sqrt(pi)
        sym = (root[:, None] * q) / root[None, :]
        sym = (sym + sym.T) / 2
        self._eigvals, self._eigvecs = np.linalg.eigh(sym)
        self._root = root

    def _cached(self, dt):
        """(P(dt), sampling parameters) for ``dt``, computed once per dt."""
        key = float(dt)
        entry = self._cache.get(key)
        if entry is None:
            if key == 0.0:
                p = np.eye(4)
            else:
                u = self._eigvecs
                core = (u * np.exp(self._eigvals * key)) @ u.T
                p = (core / self._root[:, None]) * self._root[None, :]
                p = np.clip(p, 0.0, None)
                p /= p.sum(axis=1, keepdims=True)

            leave = 1.0 - np.diag(p)  # probability each base changes
            pmax = float(leave.max())
            if pmax > 0:
                off = p.copy()
                np.fill_diagonal(off, 0.0)
                off_cum = np.cumsum(off / off.sum(axis=1, keepdims=True), axis=1)
                accept = leave / pmax
            else:
                off_cum = accept = None
            entry = (p, pmax, accept, off_cum, np.cumsum(p, axis=1)[:, :3])
            if len(self._cache) > 256:
                self._cache.clear()
            self._cache[key] = entry
        return entry

    def transition_matrix(self, dt=1.0):
        """P(dt): row i is the distribution of the base after dt generations."""
        return self._cached(dt)[0]

    # ----------------------------------------------------------- simulation

    # Below this expected number of changed sites, sampling cost is dominated
    # by drawing a random number per site, so draw only the changed sites.
    _SPARSE_EXPECTED_CHANGES = 24

    def _changes_uniform(self, codes, dt):
        """
        Samples which sites change over ``dt`` generations.  Returns
        ``(sites, new_codes)`` for the sites whose base differs afterwards.

        Both branches sample exactly from P(dt) for every A/C/G/T site
        independently (codes >= 4 are never touched).

        sparse: every site is a candidate with probability pmax = max_b P(b
            changes); a candidate with base b is kept with probability
            P(b changes)/pmax (thinning; Lewis & Shedler 1979), then given a new
            base drawn from the off-diagonal of row b.  Cost is O(number of
            changes), not O(sites).
        dense:  one uniform draw per site against the cumulative rows of P.
        """
        _, pmax, accept, off_cum, cum = self._cached(dt)
        n = codes.size
        empty = (np.empty(0, dtype=np.intp), np.empty(0, dtype=np.uint8))
        if n == 0 or pmax == 0.0:
            return empty

        if n * pmax < self._SPARSE_EXPECTED_CHANGES:
            k = int(self.rng.binomial(n, pmax))
            if k == 0:
                return empty
            sites = self.rng.choice(n, size=k, replace=False)
            base = codes[sites]
            valid = base < 4
            sites, base = sites[valid], base[valid]
            draws = self.rng.random((2, sites.size))
            keep = draws[0] < accept[base]
            sites, base = sites[keep], base[keep]
            new = (draws[1][keep][:, None] >= off_cum[base][:, :3]).sum(axis=1)
            return sites, new.astype(np.uint8)

        sites = np.flatnonzero(codes < 4)
        base = codes[sites]
        draws = self.rng.random(sites.size)
        new = (draws[:, None] >= cum[base]).sum(axis=1).astype(np.uint8)
        changed = new != base
        return sites[changed], new[changed]

    def _changes(self, codes, dt):
        """Like ``_changes_uniform`` but honouring per-site rates, if any."""
        if self._rate_groups is None:
            return self._changes_uniform(codes, dt)
        if codes.size != self._n_rate_sites:
            raise ValueError(
                f"sequence length {codes.size} does not match the "
                f"{self._n_rate_sites} site rates set on this model"
            )
        if not self._rate_groups:  # every site invariant
            return np.empty(0, dtype=np.intp), np.empty(0, dtype=np.uint8)
        sites, new = [], []
        for rate, idx in self._rate_groups:
            s_g, n_g = self._changes_uniform(codes[idx], dt * rate)
            sites.append(idx[s_g])
            new.append(n_g)
        return np.concatenate(sites), np.concatenate(new)

    def evolve_codes(self, codes, dt=1.0):
        """
        Evolves an array of base codes (0-3 = ACGT).  Codes >= 4 (gaps,
        ambiguity characters, ...) are left untouched.  Returns a new array.
        """
        out = codes.copy()
        sites, new = self._changes(codes, dt)
        out[sites] = new
        return out

    def evolve(self, seq, dt=1.0):
        """
        Evolves a string for ``dt`` generations.  Characters other than
        A, C, G, T (e.g. ``-`` or ``N``) pass through unchanged.
        """
        raw = np.frombuffer(seq.encode("latin-1"), dtype=np.uint8)
        sites, new = self._changes(_LUT[raw], dt)
        if sites.size == 0:
            return seq
        result = raw.copy()
        result[sites] = _DECODE[new]
        return result.tobytes().decode("latin-1")

    # ---------------------------------------------------------------- indels
    # Not used by the simulator yet; kept as a single shared implementation.

    def insert_indel(self, seq):
        indel_len = 3 * int(self.rng.integers(1, 4))
        pos = int(self.rng.integers(0, len(seq) + 1))
        indel = "".join(self.rng.choice(list(BASES), size=indel_len))
        return seq[:pos] + indel + seq[pos:]

    def delete_indel(self, seq):
        indel_len = 3 * int(self.rng.integers(1, 4))
        if indel_len >= len(seq):
            return seq
        start = int(self.rng.integers(0, len(seq) - indel_len + 1))
        return seq[:start] + seq[start + indel_len :]

    def execute_indel(self, seq):
        if self.rng.random() < 0.5:
            return self.delete_indel(seq)
        return self.insert_indel(seq)


class JukesCantor(SubstitutionModel):
    """JC69: equal base frequencies, all substitutions equally likely."""

    def __init__(self, mu, rng=None, site_rates=None):
        super().__init__(mu, rng=rng, site_rates=site_rates)


class Kimura(SubstitutionModel):
    """K80 (Kimura 2-parameter): equal frequencies, transition/transversion bias."""

    def __init__(self, mu, kappa=DEFAULT_KAPPA, rng=None, site_rates=None):
        super().__init__(mu, kappa=kappa, rng=rng, site_rates=site_rates)


class Felsenstein(SubstitutionModel):
    """F81: base frequencies taken from ``seq``, no transition bias."""

    def __init__(self, seq, mu, rng=None, site_rates=None):
        super().__init__(
            mu, freqs=base_frequencies(seq), rng=rng, site_rates=site_rates
        )


class HKY85(SubstitutionModel):
    """HKY85 (Hasegawa-Kishino-Yano): base frequencies from ``seq`` plus kappa."""

    def __init__(self, seq, mu, kappa=DEFAULT_KAPPA, rng=None, site_rates=None):
        super().__init__(
            mu,
            freqs=base_frequencies(seq),
            kappa=kappa,
            rng=rng,
            site_rates=site_rates,
        )


_ALIASES = {
    "jukescantor": "jukescantor",
    "jc": "jukescantor",
    "jc69": "jukescantor",
    "kimura": "kimura",
    "k80": "kimura",
    "k2p": "kimura",
    "felsenstein": "felsenstein",
    "f81": "felsenstein",
    "hasegawa": "hasegawa",
    "hky": "hasegawa",
    "hky85": "hasegawa",
}


def make_model(name, mu, seq=None, kappa=DEFAULT_KAPPA, rng=None, site_rates=None):
    """
    Builds a model by name (see EVOL_MODELS).  ``seq`` supplies the base
    frequencies for the frequency-aware models (felsenstein, hasegawa); with no
    ``seq`` they use uniform frequencies.  ``site_rates`` optionally gives each
    site its own relative rate (see ``RateVariation``).
    """
    try:
        key = _ALIASES[name.lower()]
    except KeyError:
        raise ValueError(f"Unknown evolutionary model: {name!r}") from None
    seq = "" if seq is None else seq
    if key == "jukescantor":
        return JukesCantor(mu, rng=rng, site_rates=site_rates)
    if key == "kimura":
        return Kimura(mu, kappa=kappa, rng=rng, site_rates=site_rates)
    if key == "felsenstein":
        return Felsenstein(seq, mu, rng=rng, site_rates=site_rates)
    return HKY85(seq, mu, kappa=kappa, rng=rng, site_rates=site_rates)
