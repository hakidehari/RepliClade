

import stat
import sys
import textwrap
from pathlib import Path

import pytest

# The thesis-era binary lived in the (now untracked) filesystem/ folder.
BUNDLED_PHYML = (
    Path(__file__).resolve().parent.parent
    / "filesystem/alignment/executables/PhyML-3.1_linux64"
)

_STUB_COMMON = '''
import sys
args = sys.argv[1:]
def read_fasta(path):
    recs, name = [], None
    for line in open(path):
        line = line.strip()
        if line.startswith(">"):
            name = line[1:]; recs.append([name, ""])
        elif line:
            recs[-1][1] += line
    return recs
def pad(recs):
    width = max(len(s) for _, s in recs)
    return [(n, s + "-" * (width - len(s))) for n, s in recs]
def fasta(recs):
    return "".join(f">{n}\\n{s}\\n" for n, s in recs)
def die(msg):
    sys.stderr.write(msg + "\\n"); sys.exit(2)
'''

_STUBS = {
    # MUSCLE 3.x: muscle -in IN -out OUT -quiet
    "muscle3": '''
if args == ["-version"]:
    print("MUSCLE v3.8.1551 by Robert C. Edgar"); sys.exit(0)
if "-in" not in args or "-out" not in args or "-quiet" not in args or len(args) != 5:
    die("muscle3 stub: unexpected arguments %r" % args)
recs = pad(read_fasta(args[args.index("-in") + 1]))
open(args[args.index("-out") + 1], "w").write(fasta(reversed(recs)).lower())
''',
    # MUSCLE 5.x: muscle -align IN -output OUT
    "muscle5": '''
if args == ["-version"]:
    print("muscle 5.3.linux64 [d9725ac]"); print("Built Nov 10 2024 22:58:59"); sys.exit(0)
if len(args) != 4 or args[0] != "-align" or args[2] != "-output":
    die("muscle5 stub: unexpected arguments %r" % args)
recs = pad(read_fasta(args[1]))
open(args[3], "w").write(fasta(reversed(recs)))
''',
    # MAFFT: mafft --auto --quiet IN > stdout
    "mafft": '''
if len(args) != 3 or args[:2] != ["--auto", "--quiet"]:
    die("mafft stub: unexpected arguments %r" % args)
sys.stdout.write(fasta(pad(read_fasta(args[2]))).replace("-", "."))
''',
    # Clustal Omega: clustalo -i IN -o OUT --force --outfmt=fa
    "clustalo": '''
if sorted(args) != sorted(["-i", args[1], "-o", args[3], "--force", "--outfmt=fa"]) or args[0] != "-i" or args[2] != "-o":
    die("clustalo stub: unexpected arguments %r" % args)
open(args[3], "w").write(fasta(pad(read_fasta(args[1]))))
''',
}


def write_stub(directory, filename, body):
    path = Path(directory) / filename
    path.write_text(f"#!{sys.executable}\n" + textwrap.dedent(_STUB_COMMON) + textwrap.dedent(body))
    path.chmod(path.stat().st_mode | stat.S_IEXEC | stat.S_IXGRP | stat.S_IXOTH)
    return path


@pytest.fixture
def stub_tools(tmp_path, monkeypatch):
    """
    Factory that installs stand-in aligners in an isolated bin directory which
    becomes the whole PATH: ``stub_tools("muscle3", "mafft")``.  The stand-ins
    reject any command line that real MUSCLE/MAFFT/Clustal Omega would not accept.
    """
    bindir = tmp_path / "bin"
    bindir.mkdir()
    monkeypatch.setenv("PATH", str(bindir))
    for var in ("MUSCLE", "MAFFT", "CLUSTALO", "PHYML"):
        monkeypatch.delenv(f"REPLICLADE_{var}", raising=False)

    def install(*flavors):
        for flavor in flavors:
            write_stub(bindir, flavor.rstrip("35"), _STUBS[flavor])
        return bindir

    return install


EXAMPLES = Path(__file__).resolve().parent.parent / "examples"


@pytest.fixture
def real_phyml(monkeypatch):
    """A real PhyML: one on PATH, else the thesis-era binary if it is still on disk."""
    import shutil

    found = shutil.which("phyml") or shutil.which("PhyML")
    if found is None:
        if not BUNDLED_PHYML.exists() or not sys.platform.startswith("linux"):
            pytest.skip("PhyML not installed (put `phyml` on PATH)")
        found = str(BUNDLED_PHYML)
    monkeypatch.setenv("REPLICLADE_PHYML", found)
    return found
