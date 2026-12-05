import pytest

from repliclade.util.seq_util import (
    column_entropy,
    gc_content,
    in_conserved_region,
    nucleotide_counts,
)


def test_gc_content_and_counts():
    assert gc_content("GGCC") == 1.0
    assert gc_content("ATGC") == 0.5
    assert gc_content("") == 0.0
    assert nucleotide_counts("AACGT") == {"A": 2, "C": 1, "G": 1, "T": 1}


def test_column_entropy_values():
    ent = column_entropy(["AAAC", "AACC", "ACGC", "ACTC"])
    assert ent[0] == 0.0  # AAAA
    assert ent[1] == pytest.approx(1.0)  # AACC: two equally common bases
    assert ent[2] == pytest.approx(2.0)  # A,C,G,T
    assert ent[3] == 0.0  # CCCC


def test_column_entropy_counts_gaps_as_a_state():
    ent = column_entropy(["A-", "A-", "AC", "AC"])
    assert ent[0] == 0.0
    assert ent[1] == pytest.approx(1.0)


def test_column_entropy_validation():
    with pytest.raises(ValueError):
        column_entropy([])
    with pytest.raises(ValueError):
        column_entropy(["ACG", "AC"])


def test_in_conserved_region():
    regions = {"r1": (2, 4), "r2": (10, 12)}
    assert in_conserved_region(3, regions) and in_conserved_region(12, regions)
    assert not in_conserved_region(5, regions)
