"""
Wrappers for the external programs RepliClade relies on: multiple sequence
aligners (MUSCLE, MAFFT, Clustal Omega) and PhyML for maximum-likelihood trees.

Everything works on in-memory data: sequences go in as ``(name, sequence)``
pairs, aligned sequences / trees come back.  Temporary files live in a private
temporary directory.  Nothing depends on "the newest file in a folder".

The programs are *not* bundled.  They are looked up on ``PATH`` (or through an
environment variable such as ``REPLICLADE_MUSCLE=/path/to/muscle``), so any
version installed through conda, apt, brew, ... can be used.

Why these programs
------------------
Alignment: MUSCLE (Edgar 2004; version 5: Edgar 2022), MAFFT (Katoh & Standley
2013) and Clustal Omega (Sievers et al. 2011) are widely used general-purpose
multiple sequence aligners.  Any one of them can be used because the pipeline only
needs an alignment back; on the easy example data in ``examples/`` the three
aligners agree on about 99.8% of aligned residue pairs (see
tests/test_real_tools.py).  Trees: PhyML (Guindon & Gascuel 2003; Guindon et al.
2010) implements maximum-likelihood estimation under the same substitution models
the simulator uses (JC69, K80, F81, HKY85) with optional gamma rate variation.
Sequence and tree objects are Biopython's (Cock et al. 2009; Talevich et al. 2012).

Tested against: MUSCLE 3.8.1551 and 5.3, MAFFT 7.490, Clustal Omega 1.2.4 and
PhyML 3.0 (2012).  Other versions should work if their command lines match the
ones below; a mismatch surfaces as a ToolError carrying the program's own message.

References
----------
Cock, P. J. A. et al. (2009). Biopython: freely available Python tools for
    computational molecular biology and bioinformatics. Bioinformatics
    25:1422-1423.
Edgar, R. C. (2004). MUSCLE: multiple sequence alignment with high accuracy and
    high throughput. Nucleic Acids Research 32:1792-1797.
Edgar, R. C. (2022). Muscle5: High-accuracy alignment ensembles enable unbiased
    assessments of sequence homology and phylogeny. Nature Communications 13:6968.
Guindon, S. & Gascuel, O. (2003). A simple, fast, and accurate algorithm to
    estimate large phylogenies by maximum likelihood. Systematic Biology
    52:696-704.
Guindon, S. et al. (2010). New algorithms and methods to estimate
    maximum-likelihood phylogenies: assessing the performance of PhyML 3.0.
    Systematic Biology 59:307-321.
Katoh, K. & Standley, D. M. (2013). MAFFT multiple sequence alignment software
    version 7. Molecular Biology and Evolution 30:772-780.
Sievers, F. et al. (2011). Fast, scalable generation of high-quality protein
    multiple sequence alignments using Clustal Omega. Molecular Systems Biology
    7:539.
Talevich, E. et al. (2012). Bio.Phylo: a unified toolkit for processing,
    analyzing and visualizing phylogenetic trees in Biopython. BMC Bioinformatics
    13:209.
"""
import os
import re
import shutil
import subprocess
import tempfile
from pathlib import Path

from Bio import AlignIO, Phylo, SeqIO
from Bio.Align import MultipleSeqAlignment
from Bio.Seq import Seq
from Bio.SeqRecord import SeqRecord

ALIGNERS = ("muscle", "mafft", "clustalo")

# names tried on PATH for each program
_EXECUTABLES = {
    "muscle": ("muscle",),
    "mafft": ("mafft",),
    "clustalo": ("clustalo",),
    "phyml": ("phyml", "PhyML", "phyml-mpi", "PhyML-3.1_linux64"),
}
_INSTALL_HINTS = {
    "muscle": "conda install -c bioconda muscle   (or: apt install muscle)",
    "mafft": "conda install -c bioconda mafft   (or: apt install mafft)",
    "clustalo": "conda install -c bioconda clustalo   (or: apt install clustalo)",
    "phyml": "conda install -c bioconda phyml   (or: apt install phyml)",
}

# RepliClade model name -> PhyML model name
PHYML_MODELS = {
    "jukescantor": "JC69",
    "kimura": "K80",
    "felsenstein": "F81",
    "hasegawa": "HKY85",
}


class ToolNotFoundError(RuntimeError):
    """A required external program could not be found."""


class ToolError(RuntimeError):
    """An external program failed or produced unusable output."""


# ------------------------------------------------------------- discovery


def find_tool(name):
    """
    Path of the executable for ``name`` ('muscle', 'mafft', 'clustalo', 'phyml').

    ``REPLICLADE_<NAME>`` (e.g. REPLICLADE_PHYML) takes precedence over PATH.
    Raises ToolNotFoundError with installation advice.
    """
    override = os.environ.get(f"REPLICLADE_{name.upper()}")
    if override:
        path = shutil.which(override)
        if path:
            return path
        raise ToolNotFoundError(
            f"REPLICLADE_{name.upper()}={override!r} is not an executable file"
        )
    for candidate in _EXECUTABLES[name]:
        path = shutil.which(candidate)
        if path:
            return path
    raise ToolNotFoundError(
        f"Could not find '{name}' on PATH.  Install it with:\n    "
        f"{_INSTALL_HINTS[name]}\nor point REPLICLADE_{name.upper()} at the executable."
    )


def available_aligners():
    """Names of the aligners that can be found right now, in preference order."""
    found = []
    for name in ALIGNERS:
        try:
            find_tool(name)
            found.append(name)
        except ToolNotFoundError:
            pass
    return found


def _run(cmd, cwd=None, timeout=None):
    try:
        proc = subprocess.run(
            [str(c) for c in cmd],
            cwd=cwd,
            stdin=subprocess.DEVNULL,
            capture_output=True,
            text=True,
            timeout=timeout,
        )
    except subprocess.TimeoutExpired as exc:
        raise ToolError(f"{Path(str(cmd[0])).name} timed out after {timeout}s") from exc
    except OSError as exc:
        raise ToolError(f"could not run {cmd[0]}: {exc}") from exc
    if proc.returncode != 0:
        tail = (proc.stderr or proc.stdout or "").strip()[-600:]
        raise ToolError(
            f"{Path(str(cmd[0])).name} exited with status {proc.returncode}: {tail}"
        )
    return proc


# -------------------------------------------------------------- alignment


def _muscle_major_version(exe):
    """
    MUSCLE 3 and MUSCLE 5 have incompatible command lines, so ask which one this
    is.  ``muscle -version`` prints "MUSCLE v3.8.1551 by Robert C. Edgar" for
    version 3 and "muscle 5.3.linux64 [d9725ac]" for version 5 (both checked
    against the real programs).  Unparseable output is assumed to be version 5,
    the current one.
    """
    proc = subprocess.run(
        [exe, "-version"], capture_output=True, text=True, stdin=subprocess.DEVNULL
    )
    match = re.search(r"(?i)muscle\D*(\d+)", proc.stdout + proc.stderr)
    return int(match.group(1)) if match else 5


def _align_command(aligner, exe, src, dst):
    """(command, reads_stdout) for aligning FASTA ``src`` into FASTA ``dst``."""
    if aligner == "muscle":
        # v5: `muscle -align IN -output OUT`; v3: `muscle -in IN -out OUT -quiet`
        # (both verified against the real programs, see tests/test_real_tools.py)
        if _muscle_major_version(exe) >= 5:
            return [exe, "-align", src, "-output", dst], False
        return [exe, "-in", src, "-out", dst, "-quiet"], False
    if aligner == "mafft":
        # --auto picks an alignment strategy suited to the data size; the
        # alignment is written to stdout
        return [exe, "--auto", "--quiet", src], True
    if aligner == "clustalo":
        return [exe, "-i", src, "-o", dst, "--force", "--outfmt=fa"], False
    raise ValueError(f"unknown aligner {aligner!r}; choose from {ALIGNERS}")


def align(records, aligner=None, timeout=None):
    """
    Multiple sequence alignment of ``records`` = [(name, sequence), ...].

    Returns [(name, aligned_sequence), ...] in the input order, upper-cased, with
    '-' for gaps.  ``aligner`` is 'muscle', 'mafft' or 'clustalo'; by default the
    first one found.  Names are replaced by neutral ids while the aligner runs, so
    long or odd FASTA headers (e.g. NCBI titles) are safe.  The output is checked:
    every sequence must come back, equally long, and unchanged once gaps are
    removed.
    """
    records = [(name, seq.upper().replace("-", "")) for name, seq in records]
    if len(records) < 2:
        raise ValueError("need at least two sequences to align")
    if any(not seq for _, seq in records):
        raise ValueError("cannot align an empty sequence")

    if aligner is None:
        found = available_aligners()
        if not found:
            raise ToolNotFoundError(
                "No multiple sequence aligner found.  Install one, e.g.\n    "
                + "\n    ".join(_INSTALL_HINTS[a] for a in ALIGNERS)
            )
        aligner = found[0]
    exe = find_tool(aligner)

    with tempfile.TemporaryDirectory(prefix="repliclade_") as tmp:
        src, dst = Path(tmp, "in.fasta"), Path(tmp, "out.fasta")
        with open(src, "w") as handle:
            for i, (_, seq) in enumerate(records):
                handle.write(f">s{i}\n{seq}\n")
        cmd, reads_stdout = _align_command(aligner, exe, src, dst)
        proc = _run(cmd, cwd=tmp, timeout=timeout)
        text = proc.stdout if reads_stdout else dst.read_text() if dst.exists() else ""

    from io import StringIO

    aligned = {
        rec.id: str(rec.seq).upper().replace(".", "-")
        for rec in SeqIO.parse(StringIO(text), "fasta")
    }
    result = []
    for i, (name, original) in enumerate(records):
        got = aligned.get(f"s{i}")
        if got is None:
            raise ToolError(f"{aligner} did not return sequence {name!r}")
        if got.replace("-", "") != original:
            raise ToolError(f"{aligner} altered the residues of sequence {name!r}")
        result.append((name, got))
    if len({len(seq) for _, seq in result}) != 1:
        raise ToolError(f"{aligner} returned sequences of different lengths")
    return result


# --------------------------------------------------------------- phyml


def _as_alignment(records):
    lengths = {len(seq) for _, seq in records}
    if len(lengths) != 1:
        raise ValueError("sequences must be aligned (equal length)")
    return MultipleSeqAlignment(
        [SeqRecord(Seq(seq), id=name, description="") for name, seq in records]
    )


def phyml_tree(records, model="hasegawa", gamma=True, ncat=4, timeout=None):
    """
    Maximum-likelihood tree (PhyML) for aligned ``records`` = [(name, seq), ...].

    model: a RepliClade model name (jukescantor, kimura, felsenstein, hasegawa).
    gamma: estimate gamma-distributed rate variation among sites with ``ncat``
        categories (Yang 1994); otherwise all sites share one rate.

    Returns an unrooted Bio.Phylo tree whose leaves carry the original names.
    """
    if len(records) < 3:
        raise ValueError("need at least three sequences to build a tree")
    try:
        phyml_model = PHYML_MODELS[model.lower()]
    except KeyError:
        raise ValueError(f"unknown model {model!r}; choose from {list(PHYML_MODELS)}")
    exe = find_tool("phyml")
    alias = {f"t{i:05d}": name for i, (name, _) in enumerate(records)}
    alignment = _as_alignment([(key, seq) for key, (_, seq) in zip(alias, records)])

    # -d nt: nucleotides; -m: substitution model; -b 0: no branch supports (only
    # the topology and branch lengths are compared); -v 0: no invariant-site class;
    # -c/-a e: ncat gamma rate categories with the shape estimated (Yang 1994),
    # or -c 1 for a single rate; -t e: estimate the transition/transversion ratio.
    cmd_tail = ["-d", "nt", "-m", phyml_model, "-b", "0", "-v", "0"]
    cmd_tail += ["-c", str(ncat), "-a", "e"] if gamma else ["-c", "1"]
    cmd_tail += ["--quiet", "--no_memory_check"]
    if phyml_model in ("HKY85", "K80"):
        cmd_tail += ["-t", "e"]  # estimate the transition/transversion ratio

    with tempfile.TemporaryDirectory(prefix="repliclade_") as tmp:
        phy = Path(tmp, "aln.phy")
        AlignIO.write(alignment, phy, "phylip-relaxed")
        _run([exe, "-i", phy, *cmd_tail], cwd=tmp, timeout=timeout)
        out = Path(tmp, "aln.phy_phyml_tree.txt")
        if not out.exists():
            raise ToolError("PhyML finished but wrote no tree")
        tree = Phylo.read(out, "newick")

    for leaf in tree.get_terminals():
        leaf.name = alias[leaf.name]
    return tree
