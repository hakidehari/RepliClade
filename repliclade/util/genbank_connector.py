"""
Access to NCBI: fetching GenBank records and running remote BLAST.

NCBI asks every client to identify itself with an e-mail address, and allows more
requests per second with an API key.  Both are read from the environment
(``NCBI_EMAIL``, ``NCBI_API_KEY``) -- never store them in the repository.
"""
import os

from Bio import Entrez, SeqIO
from Bio.Blast import NCBIWWW


class GenBankConnector(object):
    def __init__(self, email=None, api_key=None):
        email = email or os.environ.get("NCBI_EMAIL")
        if not email:
            raise RuntimeError(
                "NCBI requires an e-mail address for BLAST/Entrez requests.  "
                "Set the NCBI_EMAIL environment variable (and optionally "
                "NCBI_API_KEY)."
            )
        Entrez.email = email
        api_key = api_key or os.environ.get("NCBI_API_KEY")
        if api_key:
            Entrez.api_key = api_key

    @staticmethod
    def fetch_sequences(sequences):
        """
        Fetches GenBank records for one accession or a list of accessions.
        Returns a list of SeqRecords.
        """
        ids = sequences if isinstance(sequences, list) else [sequences]
        records = []
        for seq_id in ids:
            handle = Entrez.efetch(
                db="nucleotide", id=seq_id, rettype="gb", retmode="text"
            )
            records.append(SeqIO.read(handle, "genbank"))
        return records

    @staticmethod
    def blast_fasta(fasta_path, xml_path, program="blastn", database="nt"):
        """
        BLASTs the sequence in ``fasta_path`` against NCBI ``database`` and saves
        the XML result to ``xml_path`` (Altschul et al. 1990, J Mol Biol 215:403).
        This is a remote request and can take several minutes.
        """
        record = SeqIO.read(fasta_path, format="fasta")
        handle = NCBIWWW.qblast(program, database, record.format("fasta"))
        try:
            with open(xml_path, "w") as out:
                out.write(handle.read())
        finally:
            handle.close()
