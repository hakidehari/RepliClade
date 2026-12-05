"""Small helpers for working with aligned sequences."""
import numpy as np


def column_entropy(aligned_seqs):
    """
    Shannon entropy (bits) of every alignment column: H = -sum_s p_s log2 p_s over
    the characters s (A, C, G, T, '-', ...) present in the column.  Low entropy
    means a conserved column.  Entropy is a standard alignment conservation score
    (Capra & Singh 2007, Bioinformatics 23:1875-1882; Shannon 1948, Bell System
    Technical Journal 27:379-423).

    Returns {column_index: entropy}.
    """
    if not aligned_seqs:
        raise ValueError("no sequences given")
    length = len(aligned_seqs[0])
    if any(len(s) != length for s in aligned_seqs):
        raise ValueError("sequences must be aligned (equal length)")
    raw = np.array([np.frombuffer(s.encode("latin-1"), np.uint8) for s in aligned_seqs])
    n = raw.shape[0]
    entropy = {}
    for col in range(length):
        _, counts = np.unique(raw[:, col], return_counts=True)
        p = counts / n
        entropy[col] = float(-(p * np.log2(p)).sum()) + 0.0  # + 0.0 turns -0.0 into 0.0
    return entropy


def in_conserved_region(index, regions):
    """True if ``index`` lies in any (start, end) region (inclusive) of ``regions``."""
    return any(start <= index <= end for start, end in regions.values())


def gc_content(seq):
    """Fraction of G and C in ``seq`` (0 for an empty sequence)."""
    if len(seq) == 0:
        return 0.0
    return (seq.count("G") + seq.count("C")) / len(seq)


def nucleotide_counts(seq):
    """{'A': n, 'C': n, 'G': n, 'T': n} for ``seq``."""
    return {base: seq.count(base) for base in "ACGT"}
