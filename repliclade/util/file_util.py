"""Reading BLAST results."""
from Bio.Blast import NCBIXML


def find_best_hsp(hsps):
    """The highest-scoring high-scoring segment pair of a multi-HSP hit."""
    return max(hsps, key=lambda hsp: hsp.score)


def read_blast_hits(xml_path):
    """
    Reads a BLAST XML file and returns [(hit title, aligned subject sequence)],
    keeping the best HSP of each hit.  The subject sequence still contains the
    gap characters of the pairwise BLAST alignment, which are removed again when
    the hits are multiply aligned.
    """
    with open(xml_path) as handle:
        record = NCBIXML.read(handle)
    hits = []
    for alignment in record.alignments:
        hsp = find_best_hsp(alignment.hsps)
        hits.append((alignment.title, hsp.sbjct))
    return hits
