"""Persistent sequence computations and immutable shared input files."""
import errno
import hashlib
import json
import os
from pathlib import Path
import shutil
import sqlite3
import tempfile


def identity(value):
    return hashlib.sha256(json.dumps(value, sort_keys=True, separators=(",", ":")).encode()).hexdigest()


def _inside(root, relative):
    root = Path(root).resolve()
    path = (root / relative).resolve()
    if root not in path.parents:
        raise ValueError("Checkpoint path is outside its directory: " + str(relative))
    return path


def file_digest(path):
    digest = hashlib.sha256()
    with Path(path).open("rb") as handle:
        for block in iter(lambda: handle.read(1024 * 1024), b""):
            digest.update(block)
    return digest.hexdigest()


def write_json(path, value):
    path = Path(path)
    temporary = path.with_name(path.name + ".tmp")
    temporary.write_text(json.dumps(value, indent=2) + "\n")
    os.replace(temporary, path)


def link_input(source, destination):
    """Publish a read-only input view; callers own the destination path."""
    source, destination = Path(source), Path(destination)
    destination.parent.mkdir(parents=True, exist_ok=True)
    if destination.exists() and os.path.samefile(source, destination):
        return
    descriptor, name = tempfile.mkstemp(prefix=".shared-", dir=str(destination.parent))
    os.close(descriptor)
    temporary = Path(name)
    temporary.unlink()
    try:
        try:
            os.link(source, temporary)
        except OSError as exc:
            if exc.errno != errno.EXDEV:
                raise
            shutil.copyfile(source, temporary)
        os.replace(temporary, destination)
    finally:
        if temporary.exists():
            temporary.unlink()


class SequenceCache:
    """Disk-backed values keyed by a sequence digest and computation identity.

    Gene metadata and protein scores use separate files/namespaces. Keeping the
    catalog on disk bounds cross-sample memory instead of retaining every AA
    sequence or gene prediction in a process-wide dictionary.
    """
    def __init__(self, path, namespace):
        path = Path(path)
        path.parent.mkdir(parents=True, exist_ok=True)
        self.namespace = hashlib.sha256(json.dumps(namespace, sort_keys=True).encode()).hexdigest()
        self.connection = sqlite3.connect(str(path), timeout=60)
        self.connection.execute("CREATE TABLE IF NOT EXISTS sequence_values "
            "(namespace TEXT, sequence_key TEXT, value TEXT, PRIMARY KEY(namespace, sequence_key))")

    def get(self, key, default=None):
        row = self.connection.execute("SELECT value FROM sequence_values WHERE namespace=? AND sequence_key=?",
                                      (self.namespace, key)).fetchone()
        return json.loads(row[0]) if row else default

    def __contains__(self, key):
        return self.connection.execute("SELECT 1 FROM sequence_values WHERE namespace=? AND sequence_key=?",
                                       (self.namespace, key)).fetchone() is not None

    def __getitem__(self, key):
        value = self.get(key)
        if value is None:
            raise KeyError(key)
        return value

    def __setitem__(self, key, value):
        self.connection.execute("INSERT OR REPLACE INTO sequence_values VALUES (?,?,?)",
                                (self.namespace, key, json.dumps(value, allow_nan=False)))

    def commit(self):
        self.connection.commit()

    def close(self):
        self.connection.commit()
        self.connection.close()

    def __enter__(self):
        return self

    def __exit__(self, *args):
        self.close()
