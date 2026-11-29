"""Portable protein-only fork and checked ESMCapsid-S result import."""
import argparse
import csv
import hashlib
import json
import math
from itertools import zip_longest
from pathlib import Path
import shutil
import subprocess
import sys

from .shared_io import file_digest, link_input, write_json


INPUT_FILES = ("proteins.faa", "genes.tsv", "contigs.tsv")
RESULT_FILES = ("protein_scores.tsv", "contig_hallmarks.tsv")


def identity(value):
    return hashlib.sha256(json.dumps(value, sort_keys=True, separators=(",", ":")).encode()).hexdigest()


def _inside(root, relative):
    root = Path(root).resolve()
    path = (root / relative).resolve()
    if root not in path.parents:
        raise ValueError("Exchange path is outside its package: " + str(relative))
    return path


def export_screen_input(output, destination=None):
    output = Path(output).resolve()
    destination = Path(destination).resolve() if destination else output / "ScreenInput"
    preparation = json.loads((output / "Discovery/prepared.json").read_text())
    if preparation.get("status") != "completed":
        raise ValueError("Public proteins have not completed")
    marker = destination / "screen-input.json"
    if destination.exists() and any(destination.iterdir()) and not marker.is_file():
        raise ValueError("Refusing to replace an unowned screen input directory")
    destination.mkdir(parents=True, exist_ok=True)
    samples = []
    for sample in preparation["samples"]:
        name = sample["sample"]
        row = {"sample": name, "input_sha256": sample["input_sha256"], "files": {}}
        for filename in INPUT_FILES:
            source = output / "SharedGenes" / name / filename
            relative = name + "/" + filename
            target = _inside(destination, relative)
            link_input(source, target)
            row["files"][filename] = {"path": relative, "sha256": file_digest(source)}
        samples.append(row)
    value = {"schema": "viotucluster-screen-input-v1", "samples": samples}
    value["dataset_id"] = identity(samples)
    write_json(marker, value)
    return value


def load_screen_input(root):
    root = Path(root).resolve()
    value = json.loads((root / "screen-input.json").read_text())
    if value.get("schema") != "viotucluster-screen-input-v1" or value.get("dataset_id") != identity(value["samples"]):
        raise ValueError("Invalid or modified screen input manifest")
    names = set()
    for sample in value["samples"]:
        name = sample["sample"]
        if not name or Path(name).name != name or name in names or name in (".", ".."):
            raise ValueError("Invalid or duplicate exchange sample: " + name)
        names.add(name)
        if set(sample["files"]) != set(INPUT_FILES):
            raise ValueError("Incomplete protein exchange: " + name)
        for item in sample["files"].values():
            path = _inside(root, item["path"])
            if not path.is_file() or file_digest(path) != item["sha256"]:
                raise ValueError("Screen input checksum mismatch: " + str(path))
    if not names:
        raise ValueError("The screen input has no samples")
    return value


def sample_input_id(sample):
    return identity({"sample": sample["sample"], "input_sha256": sample["input_sha256"],
                     "files": {key: item["sha256"] for key, item in sample["files"].items()}})


def _write_sample_result(output, manifest, sample, model_identity):
    output = Path(output)
    folder = output / "SeprateFile" / sample["sample"] / "RoughViralPrediction/esmcapsid"
    result = {"schema": "viotucluster-screen-result-v1", "status": "completed", "sample": sample["sample"],
              "dataset_id": manifest["dataset_id"], "input_id": sample_input_id(sample),
              "model_identity": model_identity, "files": {}}
    for filename in RESULT_FILES:
        path = folder / filename
        result["files"][filename] = {"path": str(path.relative_to(output)), "sha256": file_digest(path)}
    marker = output / "ScreenResults" / (sample["sample"] + ".json")
    marker.parent.mkdir(exist_ok=True)
    write_json(marker, result)
    return result


def run_screen(config, inputs, output, screen_factory=None):
    from .hallmark import run_hallmark
    manifest = load_screen_input(inputs)
    samples = {row["sample"]: row for row in manifest["samples"]}
    def publish(sample, model_identity):
        _write_sample_result(output, manifest, samples[sample], model_identity)
    result = run_hallmark(config, None, output, screen_factory=screen_factory,
                          exchange_input=inputs, sample_callback=publish)
    # A complete replay returns before callbacks; republish checked result receipts.
    for sample in manifest["samples"]:
        _write_sample_result(output, manifest, sample, result["model_identity"])
    value = {"schema": "viotucluster-screen-results-v1", "status": "completed",
             "dataset_id": manifest["dataset_id"], "samples": list(samples),
             "model_identity": result["model_identity"]}
    write_json(Path(output) / "screen-results.json", value)
    return result


def launch_screen(config_path, inputs, output, threads=1, runner=None):
    from .capsid import load_config
    import os
    config = load_config(config_path, require_c=False)
    command = [config.get("python", sys.executable), "-m", "ViOTUcluster.screen_exchange",
               "--config", str(Path(config_path).resolve()), "--input", str(Path(inputs).resolve()),
               "--output", str(Path(output).resolve())]
    env = os.environ.copy()
    env["PYTHONPATH"] = str(Path(__file__).resolve().parent.parent) + os.pathsep + env.get("PYTHONPATH", "")
    for name in ("OMP_NUM_THREADS", "MKL_NUM_THREADS", "OPENBLAS_NUM_THREADS", "NUMEXPR_NUM_THREADS"):
        env[name] = str(threads)
    log = Path(output) / "Log/Capsid_Hallmark.log"
    log.parent.mkdir(parents=True, exist_ok=True)
    if runner is not None:
        runner(command, log, env)
    else:
        with log.open("w") as handle:
            subprocess.run(command, stdout=handle, stderr=subprocess.STDOUT, env=env, check=True)
    return json.loads((Path(output) / "screen-results.json").read_text())


def export_screen_results(source, destination):
    """Return evidence only; the large resumable score cache stays on the GPU."""
    source, destination = Path(source).resolve(), Path(destination).resolve()
    if source == destination:
        raise ValueError("Export results to a separate directory")
    value = json.loads((source / "screen-results.json").read_text())
    if value.get("schema") != "viotucluster-screen-results-v1" or value.get("status") != "completed":
        raise ValueError("S has not completed this input package")
    marker = destination / "screen-results.json"
    if destination.exists() and any(destination.iterdir()) and not marker.is_file():
        raise ValueError("Refusing to replace an unowned S results export")
    (destination / "ScreenResults").mkdir(parents=True, exist_ok=True)
    for sample in value["samples"]:
        receipt = json.loads((source / "ScreenResults" / (sample + ".json")).read_text())
        if receipt.get("dataset_id") != value["dataset_id"] or receipt.get("model_identity") != value["model_identity"]:
            raise ValueError("Mixed S result receipts")
        for filename, entry in receipt["files"].items():
            path = _inside(source, entry["path"])
            if file_digest(path) != entry["sha256"]:
                raise ValueError("Changed S evidence during export")
            relative = sample + "/" + filename
            link_input(path, _inside(destination, relative))
            entry["path"] = relative
        write_json(destination / "ScreenResults" / (sample + ".json"), receipt)
    write_json(marker, value)
    return value


def import_screen_sample(results, expected, output, sample_name, required_model=None, manifest=None):
    """Validate content and mapping before making S evidence visible to fusion."""
    from Bio import SeqIO
    results, output = Path(results).resolve(), Path(output).resolve()
    expected = Path(expected).resolve()
    manifest = manifest if manifest is not None else load_screen_input(expected)
    samples = {row["sample"]: row for row in manifest["samples"]}
    sample = samples[sample_name]
    marker = results / "ScreenResults" / (sample_name + ".json")
    value = json.loads(marker.read_text())
    if (value.get("schema") != "viotucluster-screen-result-v1" or value.get("status") != "completed"
            or value.get("sample") != sample_name or value.get("input_id") != sample_input_id(sample)
            or value.get("dataset_id") != manifest["dataset_id"]):
        raise ValueError("S result belongs to a different protein input: " + sample_name)
    if not value.get("model_identity") or (required_model and value["model_identity"] != required_model):
        raise ValueError("Mixed or missing S model identities")
    if set(value["files"]) != set(RESULT_FILES):
        raise ValueError("Incomplete S result files")
    paths = {}
    for filename, item in value["files"].items():
        path = _inside(results, item["path"])
        if not path.is_file() or file_digest(path) != item["sha256"]:
            raise ValueError("S result checksum mismatch: " + filename)
        paths[filename] = path
    def table(path):
        with Path(path).open() as handle:
            yield from csv.DictReader(handle, delimiter="\t")
    contigs = {row["contig_id"]: row for row in table(_inside(expected, sample["files"]["contigs.tsv"]["path"]))}
    genes = table(_inside(expected, sample["files"]["genes.tsv"]["path"]))
    proteins = SeqIO.parse(_inside(expected, sample["files"]["proteins.faa"]["path"]), "fasta")
    scores = table(paths["protein_scores.tsv"])
    positives = {name: [] for name in contigs}
    # Public gene/FAA rows and S output rows have the same canonical order.
    # Stream them together rather than retaining all AA and score rows in RAM.
    for gene, protein, row in zip_longest(genes, proteins, scores):
        if gene is None or protein is None or row is None or gene["protein_id"] != protein.id or row["protein_id"] != protein.id:
            raise ValueError("S result does not cover every input protein in canonical order")
        if (row["contig_id"] != gene["contig_id"] or any(str(row[key]) != str(gene[source]) for key, source in
                (("gene_start", "start"), ("gene_end", "end"), ("gene_strand", "strand"), ("partial", "partial")))):
            raise ValueError("S result gene coordinates differ")
        if row["input_status"] == "valid":
            if row["capsid_pred"] not in ("0", "1") or any(not math.isfinite(float(row[key])) or not 0 <= float(row[key]) <= 1
                    for key in ("normal_score", "hardneg_score")):
                raise ValueError("Invalid S score or decision")
            if row["capsid_pred"] == "1":
                positives[row["contig_id"]].append(row["protein_id"])
    seen = set()
    for row in table(paths["contig_hallmarks.tsv"]):
        name = row["contig_id"]
        if name not in contigs or name in seen:
            raise ValueError("Unknown or duplicated S contig")
        seen.add(name)
        ids = row["capsid_protein_ids"].split(";") if row["capsid_protein_ids"] else []
        if (int(row["length_bp"]) != int(contigs[name]["length_bp"]) or int(row["capsid_count"]) != len(positives[name])
                or ids != positives[name]):
            raise ValueError("S contig evidence disagrees with protein decisions")
    if seen != set(contigs):
        raise ValueError("S result does not cover every input contig exactly once")
    destination = output / "SeprateFile" / sample_name / "RoughViralPrediction/esmcapsid"
    for filename, source in paths.items():
        link_input(source, destination / filename)
    write_json(destination / "imported.json", value)
    return value


def main(argv=None):
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--config", required=True)
    parser.add_argument("--input", required=True)
    parser.add_argument("--output", required=True)
    args = parser.parse_args(argv)
    print(json.dumps(run_screen(args.config, args.input, args.output), indent=2))


if __name__ == "__main__":
    main()
