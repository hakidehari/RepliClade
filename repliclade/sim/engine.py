"""
Forward simulation of a gene family: substitutions, duplications, extinctions.

This module is deliberately pure: no prompts, printing, or file I/O.  Given an
ancestral sequence and a set of parameters it returns a ``SimulationResult``.

Model
-----
Time is measured in generations.  Each living lineage independently

  * duplicates at rate ``p_dup`` per generation (a new lineage "buds" off with
    a copy of the current sequence; the parent lineage continues), and
  * goes extinct at rate ``p_ext`` per generation (never the last survivor),

and its sequence evolves under a continuous-time substitution model
(``repliclade.util.evolve``).  Event times are drawn as a continuous-time
Markov process (Gillespie), so a run costs O(number of events) instead of
O(generations x lineages): substitution models are time-homogeneous, so a
lineage is only brought up to date (in a single jump of ``dt`` generations)
when something happens to it, and once at the end.

Rates are expressed relative to the substitution rate so the simulation keeps
biologically sensible proportions however much time is compressed:

    p_dup = rho_dup * mu        p_ext = rho_ext * mu

so the expected number of events per lineage over a run is rho times the
expected substitutions per site (mu * generations).  Real gene families
gain/lose genes at roughly 0.001-0.01 events per gene per million years while
a site substitutes at roughly 0.002 per million years in mammals, i.e. rho of
order 1.

Only extant lineages are observable in real data, so ``extant_gene_tree`` (the
gene tree with extinct tips pruned) is the true tree to compare inferred trees
against (the "reconstructed" tree of Nee et al. 1994).
``simulate_conditioned`` re-runs until enough genes survive, i.e. it samples the
process conditioned on the observed family size.

Why these choices
-----------------
* Duplication and loss as a linear birth-death process with equal default rates
  is the standard model of gene-family size evolution (Hahn et al. 2005; De Bie
  et al. 2006).  Empirical rates are of order 1e-3 to 1e-2 events per gene per
  million years (Hahn et al. 2005; Lynch & Conery 2000) -- see
  ``repliclade_constants`` for how that translates into rho.
* Event times are exact draws from the continuous-time process (Gillespie 1977).
* Among-site rate variation is drawn once per simulation and inherited by every
  lineage (Yang 1994): a site that is conserved in one gene copy is conserved in
  all of them.

References
----------
De Bie, T., Cristianini, N., Demuth, J. P. & Hahn, M. W. (2006). CAFE: a
    computational tool for the study of gene family evolution. Bioinformatics
    22:1269-1271.
Gillespie, D. T. (1977). Exact stochastic simulation of coupled chemical
    reactions. Journal of Physical Chemistry 81:2340-2361.
Hahn, M. W., De Bie, T., Stajich, J. E., Nguyen, C. & Cristianini, N. (2005).
    Estimating the tempo and mode of gene family evolution from comparative
    genomic data. Genome Research 15:1153-1160.
Lynch, M. & Conery, J. S. (2000). The evolutionary fate and consequences of
    duplicate genes. Science 290:1151-1155.
Nee, S., May, R. M. & Harvey, P. H. (1994). The reconstructed evolutionary
    process. Philosophical Transactions of the Royal Society B 344:305-311.
Yang, Z. (1994). Maximum likelihood phylogenetic estimation from DNA sequences
    with variable rates over sites: approximate methods. Journal of Molecular
    Evolution 39:306-314.
"""
import copy
from dataclasses import dataclass, field
from typing import List, Optional

from Bio.Phylo.BaseTree import Clade, Tree

from repliclade.common.repliclade_constants import DEFAULT_RHO_DUP, DEFAULT_RHO_EXT
from repliclade.util.evolve import DEFAULT_KAPPA, RateVariation, as_rng, make_model


class SimulationTooLarge(RuntimeError):
    """Raised when a run exceeds ``SimulationParams.max_lineages``."""


@dataclass
class SimulationParams:
    generations: int
    mu: float  # expected substitutions per site per generation
    model: str = "hasegawa"
    kappa: float = DEFAULT_KAPPA
    rho_dup: float = DEFAULT_RHO_DUP  # duplication rate / mu
    rho_ext: float = DEFAULT_RHO_EXT  # extinction rate / mu
    # With rho_dup > rho_ext a family grows exponentially; refuse runaway runs.
    max_lineages: int = 10_000
    # Rate variation among sites (see RateVariation): gamma shape (None = every
    # site evolves at the same rate), fraction of invariant sites, #categories.
    alpha: Optional[float] = None
    pinvar: float = 0.0
    ncat: int = 4

    @property
    def p_dup(self):
        return self.rho_dup * self.mu

    @property
    def p_ext(self):
        return self.rho_ext * self.mu

    def validate(self):
        if self.generations < 0:
            raise ValueError("generations must be non-negative")
        if self.mu < 0 or self.rho_dup < 0 or self.rho_ext < 0:
            raise ValueError("mu, rho_dup and rho_ext must be non-negative")
        RateVariation(self.alpha, self.pinvar, self.ncat)  # validates the arguments


@dataclass
class Lineage:
    """One gene copy.  Ids start at 1 (the ancestor) and follow birth order."""

    id: int
    seq: str
    birth_time: float
    parent_id: Optional[int] = None
    death_time: Optional[float] = None  # None while alive / if it survives
    synced_to: float = 0.0  # time up to which ``seq`` has been evolved
    model: object = field(default=None, repr=False)

    @property
    def alive(self):
        return self.death_time is None


@dataclass
class Event:
    time: float
    kind: str  # "duplication" | "extinction"
    lineage: int  # lineage the event happened to
    new_lineage: Optional[int] = None  # id of the new copy (duplications)
    seq: str = ""  # sequence of ``lineage`` at the event

    def to_dict(self):
        return {
            "time": self.time,
            "event": self.kind,
            "lineage": self.lineage,
            "new_lineage": self.new_lineage,
            "sequence": self.seq,
        }


@dataclass
class SimulationResult:
    params: SimulationParams
    lineages: List[Lineage]  # every lineage ever, ordered by id
    events: List[Event]  # chronological
    true_tree: Tree  # budding topology, see ``build_true_tree``
    gene_tree: Tree  # bifurcating gene tree with branch lengths (all lineages)
    extant_gene_tree: Tree  # gene_tree with extinct tips pruned
    site_rates: object = None  # relative rate of each site (shared by all lineages)
    attempts: int = 1  # runs needed by simulate_conditioned

    @property
    def extant(self):
        return [l for l in self.lineages if l.alive]

    @property
    def extinct(self):
        return [l for l in self.lineages if not l.alive]


def simulate(ancestor, params, rng=None):
    """Runs one simulation from ``ancestor`` and returns a SimulationResult."""
    params.validate()
    rng = as_rng(rng)
    horizon = float(params.generations)

    # Rate variation is a property of the *site* (alignment column), so it is drawn
    # once and inherited by every lineage, including duplicates.
    site_rates = None
    if params.alpha is not None or params.pinvar > 0:
        site_rates = RateVariation(params.alpha, params.pinvar, params.ncat).draw(
            len(ancestor), rng
        )

    def new_lineage(lineage_id, seq, t, parent_id=None):
        model = make_model(
            params.model,
            params.mu,
            seq=seq,
            kappa=params.kappa,
            rng=rng,
            site_rates=site_rates,
        )
        return Lineage(lineage_id, seq, t, parent_id, synced_to=t, model=model)

    def sync(lin, t):
        if t > lin.synced_to:
            lin.seq = lin.model.evolve(lin.seq, dt=t - lin.synced_to)
            lin.synced_to = t

    lineages = {1: new_lineage(1, ancestor, 0.0)}
    alive = [1]
    events = []
    t = 0.0

    while True:
        n = len(alive)
        rate_dup = params.p_dup * n
        rate_ext = params.p_ext * n if n > 1 else 0.0  # the last survivor is kept
        total = rate_dup + rate_ext
        if total <= 0.0:
            break
        t += rng.exponential(1.0 / total)
        if t >= horizon:
            break

        pick = int(rng.integers(n))
        lin = lineages[alive[pick]]
        sync(lin, t)

        if rng.random() * total < rate_dup:
            child = new_lineage(len(lineages) + 1, lin.seq, t, parent_id=lin.id)
            lineages[child.id] = child
            if len(lineages) > params.max_lineages:
                raise SimulationTooLarge(
                    f"more than {params.max_lineages} lineages by generation "
                    f"{t:.0f}; lower the duplication rate, the number of "
                    "generations, or mu"
                )
            alive.append(child.id)
            events.append(Event(t, "duplication", lin.id, child.id, lin.seq))
        else:
            lin.death_time = t
            alive[pick] = alive[-1]
            alive.pop()
            events.append(Event(t, "extinction", lin.id, None, lin.seq))

    for lid in alive:
        sync(lineages[lid], horizon)

    ordered = [lineages[i] for i in sorted(lineages)]
    for lin in ordered:
        lin.model = None  # drop the (large-ish) model objects from the result
    gene_tree = build_gene_tree(ordered, events, horizon)
    return SimulationResult(
        params,
        ordered,
        events,
        build_true_tree(ordered),
        gene_tree,
        prune_extinct(gene_tree, ordered),
        site_rates,
    )


def simulate_conditioned(ancestor, params, rng=None, min_extant=2, max_tries=10_000):
    """
    Like ``simulate`` but re-runs (rejection sampling) until at least
    ``min_extant`` lineages survive, i.e. samples the process conditioned on
    the observed family size.  ``result.attempts`` records how many runs it took.
    """
    rng = as_rng(rng)
    for attempt in range(1, max_tries + 1):
        result = simulate(ancestor, params, rng)
        if len(result.extant) >= min_extant:
            result.attempts = attempt
            return result
    raise SimulationTooLarge(
        f"no run in {max_tries} attempts had at least {min_extant} surviving "
        "lineages; raise the duplication rate or the number of generations"
    )


def prune_extinct(gene_tree, lineages):
    """
    Copy of ``gene_tree`` with extinct tips removed.  Nodes left with a single
    child are collapsed, and their branch lengths are added to the child's, so
    root-to-tip distances of surviving tips are unchanged.
    """
    tree = copy.deepcopy(gene_tree)
    extinct = [l for l in lineages if not l.alive]
    if len(extinct) == len(lineages):
        return tree
    for lin in extinct:
        tree.prune(name=str(lin.id))
    return tree


def build_true_tree(lineages):
    """
    The 'budding' tree used by the original RepliClade: each lineage is a clade
    named by its id, nested under the lineage it was copied from.  Branch
    lengths are birth-time offsets from the parent lineage's birth.
    """
    clades = {l.id: Clade(name=str(l.id)) for l in lineages}
    by_id = {l.id: l for l in lineages}
    for lin in lineages:
        if lin.parent_id is None:
            clades[lin.id].branch_length = 0.0
        else:
            parent = by_id[lin.parent_id]
            clades[lin.id].branch_length = lin.birth_time - parent.birth_time
            clades[lin.parent_id].clades.append(clades[lin.id])
    return Tree(root=clades[1])


def build_gene_tree(lineages, events, horizon):
    """
    The true gene tree: every duplication splits a lineage into two daughters
    (the continuing parent copy and the new copy) at the event time.  Leaves are
    named by lineage id and sit at the lineage's death time (or the horizon for
    survivors); branch lengths are in generations.
    """
    open_clade = {1: Clade(name="1")}
    seg_start = {1: 0.0}
    root = open_clade[1]
    for ev in events:
        if ev.kind != "duplication":
            continue
        seg = open_clade[ev.lineage]
        seg.branch_length = ev.time - seg_start[ev.lineage]
        seg.name = None  # internal node now
        parent_leaf = Clade(name=str(ev.lineage))
        child_leaf = Clade(name=str(ev.new_lineage))
        seg.clades.extend([parent_leaf, child_leaf])
        open_clade[ev.lineage] = parent_leaf
        open_clade[ev.new_lineage] = child_leaf
        seg_start[ev.lineage] = seg_start[ev.new_lineage] = ev.time
    for lin in lineages:
        end = horizon if lin.alive else lin.death_time
        open_clade[lin.id].branch_length = end - seg_start[lin.id]
    return Tree(root=root, rooted=True)
