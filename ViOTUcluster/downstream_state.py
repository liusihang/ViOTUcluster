"""Content-bound checkpoints for the downstream stages and portable C input."""
import csv
import json
import os
from pathlib import Path
import shutil
import sys
import time

from .shared_io import file_digest, write_json
from .screen_exchange import identity, _inside


def table(path):
    with Path(path).open() as handle:
        yield from csv.DictReader(handle, delimiter="\t")


def write_table(path, rows, fields):
    path = Path(path)
    path.parent.mkdir(parents=True, exist_ok=True)
    temporary = path.with_name(path.name + ".tmp")
    with temporary.open("w", newline="") as handle:
        writer = csv.DictWriter(handle, fields, delimiter="\t", extrasaction="ignore")
        writer.writeheader()
        writer.writerows(rows)
    os.replace(temporary, path)


def cpu_env(threads):
    env = os.environ.copy()
    env["PYTHONPATH"] = str(Path(__file__).resolve().parent.parent) + os.pathsep + env.get("PYTHONPATH", "")
    env["CUDA_VISIBLE_DEVICES"] = ""
    for key in ("OMP_NUM_THREADS", "MKL_NUM_THREADS", "OPENBLAS_NUM_THREADS", "NUMEXPR_NUM_THREADS",
                "TF_NUM_INTRAOP_THREADS", "TF_NUM_INTEROP_THREADS"):
        env[key] = str(threads)
    return env


def executable(name):
    path = shutil.which(name)
    if path is None:
        raise ValueError("Required downstream command is not available: " + name)
    return str(Path(path).resolve())


def binary_stamp(name):
    path = Path(executable(name))
    stat = path.stat()
    return [str(path), stat.st_size, stat.st_mtime_ns]


def read_stamp(path):
    path = Path(path).resolve()
    stat = path.stat()
    return [str(path), stat.st_size, stat.st_mtime_ns]


def checkpoint(folder, name, signature, action, outputs):
    """Reuse a completed calculation only while its actual products match."""
    folder = Path(folder)
    folder.mkdir(parents=True, exist_ok=True)
    marker = folder / (name + ".json")
    signature = dict(signature, checkpoint_code=file_digest(__file__))
    previous = json.loads(marker.read_text()) if marker.is_file() else {}
    if previous.get("status") == "completed" and previous.get("signature") == signature and all(
            Path(path).is_file() and previous.get("outputs", {}).get(str(Path(path).resolve())) == file_digest(path)
            for path in outputs):
        return dict(previous, cache_reused=True)
    value = {"schema": "viotucluster-downstream-step-v1", "status": "running", "signature": signature}
    write_json(marker, value)
    started = time.monotonic()
    try:
        detail = action() or {}
        if any(not Path(path).is_file() for path in outputs):
            raise RuntimeError("Downstream step exited without all expected outputs: " + name)
        value.update(status="completed", detail=detail, cache_reused=False,
                     elapsed_seconds=round(time.monotonic() - started, 3),
                     outputs={str(Path(path).resolve()): file_digest(path) for path in outputs})
        write_json(marker, value)
        return value
    except BaseException as exc:
        value.update(status="failed", error=str(exc))
        write_json(marker, value)
        raise


def bind_files(root, names):
    return {name: {"path": name, "sha256": file_digest(Path(root) / name)} for name in names}


def checked_files(root, files):
    paths = {}
    for name, item in files.items():
        path = _inside(root, item["path"])
        if not path.is_file() or file_digest(path) != item["sha256"]:
            raise ValueError("Changed or missing downstream exchange file: " + name)
        paths[name] = path
    return paths
