"""
Where RepliClade reads and writes files.

Inputs are looked up relative to the current directory, then the workspace root.
The root is ``--workdir`` / the ``root`` argument, else ``$REPLICLADE_HOME``, else
the current directory (evaluated when a ``Workspace`` is created, not at import).

Every run writes into its own folder ``<root>/results/<name>_<timestamp>/`` so
the files of one simulation (alignments, sequences, event log, trees, parameters)
stay together and runs never overwrite each other.
"""
import json
import os
from datetime import datetime
from pathlib import Path


class Workspace:
    def __init__(self, root=None):
        chosen = root or os.environ.get("REPLICLADE_HOME") or Path.cwd()
        self.root = Path(chosen).expanduser().resolve()

    def resolve_input(self, name):
        """
        Path of the input FASTA called ``name`` (given with or without '.fasta',
        absolute, relative to the current directory, or relative to the root).
        """
        tried = []
        for base in (Path.cwd(), self.root):
            for candidate in (name, f"{name}.fasta"):
                path = (base / candidate).expanduser()
                if path in tried:
                    continue
                tried.append(path)
                if path.is_file():
                    return path.resolve()
        raise FileNotFoundError(
            f"Input file {name!r} not found.  Looked for:\n  "
            + "\n  ".join(str(p) for p in tried)
        )

    @staticmethod
    def blast_xml(fasta_path):
        """Where the BLAST results for ``fasta_path`` are (to be) stored."""
        fasta_path = Path(fasta_path)
        return fasta_path.with_name(fasta_path.name + ".xml")

    def new_run(self, stem):
        return RunDirectory(self.root / "results", stem)


class RunDirectory:
    """A fresh, uniquely named folder for the outputs of one run."""

    def __init__(self, parent, stem):
        stamp = datetime.now().strftime("%Y%m%d-%H%M%S")
        parent = Path(parent)
        parent.mkdir(parents=True, exist_ok=True)
        path, n = parent / f"{stem}_{stamp}", 1
        while True:
            try:
                path.mkdir()
                break
            except FileExistsError:
                n += 1
                path = parent / f"{stem}_{stamp}-{n}"
        self.path = path

    def write_fasta(self, name, records):
        """Writes [(name, seq)] as FASTA; returns the file path."""
        path = self.path / name
        with open(path, "w") as handle:
            for record_name, seq in records:
                handle.write(f">{record_name}\n{seq}\n")
        return path

    def write_json(self, name, obj):
        path = self.path / name
        with open(path, "w") as handle:
            json.dump(obj, handle, indent=2, default=str)
        return path

    def write_tree(self, name, tree):
        from Bio import Phylo

        path = self.path / name
        path.parent.mkdir(parents=True, exist_ok=True)
        Phylo.write(tree, path, "newick")
        return path
