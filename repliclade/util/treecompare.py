"""
Comparing an inferred tree with the true tree.

The Robinson-Foulds distance (Robinson & Foulds 1981, Mathematical Biosciences
53:131-147) counts the bipartitions of the leaves ("splits") that appear in one
tree but not the other.  Trees are compared as unrooted trees, so a rooted tree
(e.g. from UPGMA or the simulator) and an unrooted one (e.g. from PhyML) can be
compared.  Only non-trivial splits (both sides with at least two leaves) matter;
single-leaf splits are present in every tree.
"""
from dataclasses import dataclass


def splits(tree):
    """The set of non-trivial splits of ``tree``'s leaves, as frozensets of names."""
    leaves = sorted(clade.name for clade in tree.get_terminals())
    if len(set(leaves)) != len(leaves):
        raise ValueError("leaf names must be unique")
    reference, everything, found = leaves[0], frozenset(leaves), set()
    for clade in tree.get_nonterminals():
        side = frozenset(c.name for c in clade.get_terminals())
        if 1 < len(side) < len(leaves) - 1:
            found.add(side if reference not in side else everything - side)
    return frozenset(found)


@dataclass
class RFResult:
    n_leaves: int
    distance: int  # splits in exactly one of the two trees
    shared: int  # splits in both trees
    n_true: int  # non-trivial splits of the true tree
    n_inferred: int
    # distance / (n_true + n_inferred): 0 = identical, 1 = no split shared.  This is
    # a convention (it keeps the measure in [0, 1] for unresolved trees too), not
    # part of the Robinson-Foulds definition.
    normalized: float
    recovered: float  # fraction of true splits found in the inferred tree (1.0 if none)

    @property
    def identical(self):
        return self.distance == 0


def robinson_foulds(inferred, true):
    """Compares two trees over the same set of leaf names."""
    leaves_a = {c.name for c in inferred.get_terminals()}
    leaves_b = {c.name for c in true.get_terminals()}
    if leaves_a != leaves_b:
        missing = sorted(leaves_a ^ leaves_b)[:5]
        raise ValueError(f"trees have different leaves, e.g. {missing}")
    a, b = splits(inferred), splits(true)
    shared = len(a & b)
    distance = len(a) + len(b) - 2 * shared
    total = len(a) + len(b)
    return RFResult(
        n_leaves=len(leaves_a),
        distance=distance,
        shared=shared,
        n_true=len(b),
        n_inferred=len(a),
        normalized=distance / total if total else 0.0,
        recovered=shared / len(b) if b else 1.0,
    )
