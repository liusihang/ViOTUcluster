"""Exact-sequence C inference cache, including the existing frozen heads."""
import hashlib
import importlib.metadata
import inspect
import json
import os
from pathlib import Path

import numpy as np

from .shared_io import file_digest, write_json
from .screen_exchange import identity


def c_model_identity(config, root):
    """Use contents, not host paths; avoid rereading unchanged large weights."""
    from .capsid_models import ESM2CapsidEncoder, AssemblyHeads, AnnotationHeads
    root = Path(root)
    root.mkdir(parents=True, exist_ok=True)
    marker = root / "asset-fingerprints.json"
    fingerprints = json.loads(marker.read_text()) if marker.is_file() else {}
    files = []
    for key in ("c_model", "c_adapter", "assembly_heads", "annotation_heads", "head_plan"):
        if not config.get(key):
            continue
        parent = Path(config[key])
        for path in sorted(parent.rglob("*")) if parent.is_dir() else [parent]:
            if not path.is_file() or path.suffix not in (".json", ".safetensors", ".bin", ".pt", ".npz", ".txt", ".py"):
                continue
            stat = [path.stat().st_size, path.stat().st_mtime_ns]
            previous = fingerprints.get(str(path.resolve()), {})
            digest = previous.get("sha256") if previous.get("stat") == stat else None
            digest = digest or file_digest(path)
            fingerprints[str(path.resolve())] = {"stat": stat, "sha256": digest}
            files.append([key, str(path.relative_to(parent)) if parent.is_dir() else parent.name, digest])
    write_json(marker, fingerprints)
    runtime = {}
    for name in ("numpy", "torch", "transformers", "peft"):
        try:
            runtime[name] = importlib.metadata.version(name)
        except importlib.metadata.PackageNotFoundError:
            runtime[name] = None
    return identity({"assets": files, "runtime": runtime,
                     "implementation": [hashlib.sha256(inspect.getsource(cls).encode()).hexdigest()
                                        for cls in (ESM2CapsidEncoder, AssemblyHeads, AnnotationHeads)],
                     "cache_code": file_digest(__file__), "device": config["device"],
                     "batch_size": config["batch_size"], "c_token_budget": config.get("c_token_budget")})


class CharacterizationCache:
    def __init__(self, config, root, encoder_factory):
        self.config, self.encoder_factory = config, encoder_factory
        self.model_identity = c_model_identity(config, root)
        self.root = Path(root) / self.model_identity
        self.root.mkdir(exist_ok=True)
        self.inferred = 0
        self.annotation_names = [p.stem for p in sorted(Path(config["annotation_heads"]).glob("*.npz"))] if config.get("annotation_heads") else []

    def _path(self, record):
        return self.root / (hashlib.sha256(record.sequence.encode()).hexdigest() + ".npz")

    def _read(self, record):
        path = self._path(record)
        if not path.is_file():
            return None
        try:
            with np.load(path, allow_pickle=False) as saved:
                value = {name: saved[name].copy() for name in ("pooled33", "pooled28", "sasa")}
                props = json.loads(str(saved["properties"]))
                if str(saved["sequence_sha256"]) != path.stem or int(saved["aa_length"]) != len(record.sequence):
                    return None
                if any(value[name].shape != (1280,) for name in ("pooled33", "pooled28")):
                    return None
                if value["sasa"].shape != ((len(record.sequence),) if self.config.get("assembly_heads") else (0,)):
                    return None
                if any(not np.isfinite(array).all() for array in value.values()):
                    return None
                value["properties"] = props
                return value
        except (OSError, ValueError, KeyError):
            return None

    def predictions(self, records):
        from .capsid_models import AssemblyHeads, AnnotationHeads
        unique = {record.sequence: record for record in records}
        missing = [record for record in unique.values() if self._read(record) is None]
        encoder = None
        try:
            if missing:
                assembly = AssemblyHeads(self.config["assembly_heads"], self.config["head_plan"]) if self.config.get("assembly_heads") else None
                annotation = AnnotationHeads(self.config["annotation_heads"]) if self.config.get("annotation_heads") else None
                encoder = self.encoder_factory(self.config)
                # Full sequences; a long protein is a single batch, never truncated.
                ordered = sorted(missing, key=lambda r: len(r.sequence))
                batches, batch, longest = [], [], 0
                budget = self.config.get("c_token_budget", self.config["batch_size"] * 1024)
                if not isinstance(budget, int) or budget < 1:
                    raise ValueError("c_token_budget must be a positive integer")
                for record in ordered:
                    length = len(record.sequence) + 2
                    if batch and (len(batch) >= self.config["batch_size"] or max(longest, length) * (len(batch) + 1) > budget):
                        batches.append(batch)
                        batch, longest = [], 0
                    batch.append(record)
                    longest = max(longest, length)
                if batch:
                    batches.append(batch)
                for batch in batches:
                    pooled33, pooled28, residues = encoder.encode(batch)
                    annotations = annotation.predict(pooled33) if annotation else {}
                    diameters = assembly.predict("diameter", pooled28) if assembly else None
                    tnumber = assembly.predict("tnumber", pooled28) if assembly else None
                    for index, record in enumerate(batch):
                        props = {"short_axis_nm": "", "t_number": "", "t_number_score": "",
                                 "assembly_status": "completed" if assembly else "heads_not_supplied"}
                        areas = np.empty(0, dtype=np.float32)
                        if assembly:
                            label = int(tnumber[index].argmax())
                            props.update(short_axis_nm=float(diameters[index]),
                                         t_number=assembly.config["tnumber"]["classes"][label],
                                         t_number_score=float(tnumber[index, label]))
                            areas = assembly.predict("sasa", residues[index])
                            if len(areas) != len(record.sequence):
                                raise ValueError("SASA length differs from the full protein sequence")
                        for task, values in annotations.items():
                            props[task + "_pred"], props[task + "_score"] = values[index]
                        path = self._path(record)
                        temporary = path.with_suffix(".tmp.npz")
                        np.savez_compressed(temporary, pooled33=pooled33[index], pooled28=pooled28[index],
                                            sasa=areas, properties=np.array(json.dumps(props)),
                                            sequence_sha256=np.array(path.stem), aa_length=np.array(len(record.sequence)))
                        os.replace(temporary, path)
                        self.inferred += 1
        finally:
            if encoder is not None:
                encoder.close()
        for record in records:
            value = self._read(record)
            if value is None:
                raise ValueError("Invalid C prediction or cache for " + record.original_id)
            yield record, value
