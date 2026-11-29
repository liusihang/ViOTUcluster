"""Portable final-vOTU protein input and checked S/C result exchange."""
import argparse
import csv
import hashlib
import json
import math
import gzip
from itertools import zip_longest
from pathlib import Path
import sys

from Bio import SeqIO

from .shared_io import SequenceCache, file_digest, link_input, write_json
from .screen_exchange import identity, load_screen_input, sample_input_id, _inside
from .downstream_state import table, write_table, bind_files, checked_files


INPUT_FILES = ("proteins.faa", "genes.tsv", "contigs.tsv", "prior_scores.tsv")
SCORE_FIELDS = ["protein_id", "contig_id", "gene_start", "gene_end", "gene_strand", "partial",
                "aa_length", "input_status", "normal_score", "hardneg_score", "capsid_pred", "processed_aa", "truncated"]
RESULT_FILES = ("capsid_predictions.tsv", "capsid_candidates.faa", "c_embeddings.npy", "c_assembly_embeddings.npy",
                "c_embedding_ids.tsv", "capsid_properties.tsv", "capsid_sasa.tsv.gz", "votu_capsid_summary.tsv", "run.json")


def protein_key(sequence):
    sequence = str(sequence).upper()
    if sequence.endswith("*"):
        sequence = sequence[:-1]
    return hashlib.sha256(sequence.encode()).hexdigest()


def _seed_upstream_scores(root, cache):
    """Check the imported S evidence against the original portable protein input."""
    manifest = load_screen_input(root / "ScreenInput")
    model = None
    source_files = {}
    for sample in manifest["samples"]:
        folder = root / "SeprateFile" / sample["sample"] / "RoughViralPrediction/esmcapsid"
        receipt = json.loads((folder / "imported.json").read_text())
        if (receipt.get("status") != "completed" or receipt.get("input_id") != sample_input_id(sample)
                or receipt.get("dataset_id") != manifest["dataset_id"] or not receipt.get("model_identity")):
            raise ValueError("S evidence does not match the upstream protein input")
        model = model or receipt["model_identity"]
        if model != receipt["model_identity"]:
            raise ValueError("Upstream samples have mixed S model identities")
        for name, entry in receipt["files"].items():
            path = folder / name
            if file_digest(path) != entry["sha256"]:
                raise ValueError("Changed upstream S evidence: " + str(path))
            source_files[str(path.relative_to(root))] = entry["sha256"]
        genes = table(_inside(root / "ScreenInput", sample["files"]["genes.tsv"]["path"]))
        proteins = SeqIO.parse(_inside(root / "ScreenInput", sample["files"]["proteins.faa"]["path"]), "fasta")
        scores = table(folder / "protein_scores.tsv")
        for gene, protein, row in zip_longest(genes, proteins, scores):
            if gene is None or protein is None or row is None or gene["protein_id"] != protein.id or row["protein_id"] != protein.id:
                raise ValueError("Upstream S coverage is incomplete or reordered")
            if any(row[key] != gene[source] for key, source in
                   (("contig_id", "contig_id"), ("gene_start", "start"), ("gene_end", "end"), ("gene_strand", "strand"), ("partial", "partial"))):
                raise ValueError("Upstream S coordinates changed")
            if row["input_status"] != "valid":
                continue
            _validate_score(row, len(protein.seq))
            key = model + ":" + protein_key(protein.seq)
            values = {key: row[key] for key in ("normal_score", "hardneg_score", "capsid_pred", "processed_aa", "truncated")}
            previous = cache.get(key)
            if previous is not None and previous != values:
                raise ValueError("Identical proteins have inconsistent S evidence")
            cache[key] = values
        cache.commit()
    return model, source_files


def prepare_capsid_input(root, destination=None):
    root = Path(root).resolve()
    catalog = json.loads((root / "Downstream/catalog.json").read_text())
    if catalog.get("status") != "completed":
        raise ValueError("Complete the final vOTU catalog before exporting C input")
    destination = Path(destination).resolve() if destination else root / "CapsidInput"
    if destination.exists() and any(destination.iterdir()) and not (destination / "capsid-input.json").is_file():
        raise ValueError("Refusing to replace an unowned C input directory")
    destination.mkdir(parents=True, exist_ok=True)
    bundle = root / "Downstream/Genes"
    for filename in INPUT_FILES[:3]:
        link_input(bundle / filename, destination / filename)
    output_rows, covered = [], 0
    with SequenceCache(root / "Downstream/s_scores.sqlite", {"schema": "checked-upstream-s-v1"}) as cache:
        model, source_files = _seed_upstream_scores(root, cache)
        for gene, protein in zip_longest(table(bundle / "genes.tsv"), SeqIO.parse(bundle / "proteins.faa", "fasta")):
            if gene is None or protein is None or gene["protein_id"] != protein.id:
                raise ValueError("Final vOTU proteins and gene mapping differ")
            prior = cache.get(model + ":" + protein_key(protein.seq))
            row = {"protein_id": protein.id, "contig_id": gene["contig_id"], "gene_start": gene["start"],
                   "gene_end": gene["end"], "gene_strand": gene["strand"], "partial": gene["partial"],
                   "aa_length": len(protein.seq), "input_status": "valid"}
            if prior is not None:
                row.update(prior)
                covered += 1
            output_rows.append(row)
    write_table(destination / "prior_scores.tsv", output_rows, SCORE_FIELDS)
    value = {"schema": "viotucluster-capsid-input-v1", "catalog_id": catalog["catalog_id"],
             "s_model_identity": model, "upstream_evidence": source_files,
             "protein_count": len(output_rows), "scored_proteins": covered,
             "missing_score_proteins": len(output_rows) - covered, "files": bind_files(destination, INPUT_FILES)}
    value["input_id"] = identity(value)
    write_json(destination / "capsid-input.json", value)
    return value


def _validate_score(row, length):
    if row["capsid_pred"] not in ("0", "1") or any(not math.isfinite(float(row[key])) or not 0 <= float(row[key]) <= 1
                                                for key in ("normal_score", "hardneg_score")):
        raise ValueError("Invalid S scores in C input")
    processed = int(row["processed_aa"])
    if not 0 < processed <= length or int(row["truncated"]) != int(processed < length):
        raise ValueError("Invalid S processed length in C input")


def load_capsid_input(root):
    root = Path(root).resolve()
    value = json.loads((root / "capsid-input.json").read_text())
    content = {key: item for key, item in value.items() if key != "input_id"}
    if value.get("schema") != "viotucluster-capsid-input-v1" or value.get("input_id") != identity(content):
        raise ValueError("Invalid C input identity")
    if set(value["files"]) != set(INPUT_FILES):
        raise ValueError("Incomplete C protein input")
    paths = checked_files(root, value["files"])
    contigs = list(table(paths["contigs.tsv"]))
    ids = [row["contig_id"] for row in contigs]
    if len(set(ids)) != len(ids):
        raise ValueError("Duplicate final vOTU IDs")
    lengths = {row["contig_id"]: int(row["length_bp"]) for row in contigs}
    seen, covered = set(), 0
    for gene, protein, row in zip_longest(table(paths["genes.tsv"]), SeqIO.parse(paths["proteins.faa"], "fasta"), table(paths["prior_scores.tsv"])):
        if gene is None or protein is None or row is None or gene["protein_id"] != protein.id or row["protein_id"] != protein.id or protein.id in seen:
            raise ValueError("C input must cover each canonical protein exactly once")
        seen.add(protein.id)
        if gene["contig_id"] not in lengths or not 1 <= int(gene["start"]) <= int(gene["end"]) <= lengths[gene["contig_id"]]:
            raise ValueError("C gene coordinates exceed their vOTU")
        if int(row["aa_length"]) != len(protein.seq) or any(row[key] != gene[source] for key, source in
                (("contig_id", "contig_id"), ("gene_start", "start"), ("gene_end", "end"), ("gene_strand", "strand"), ("partial", "partial"))):
            raise ValueError("C S-score mapping differs from the final gene table")
        if row["capsid_pred"]:
            _validate_score(row, len(protein.seq))
            covered += 1
        elif any(row[key] for key in ("normal_score", "hardneg_score", "processed_aa", "truncated")):
            raise ValueError("Partial S evidence in C input")
    if len(seen) != value["protein_count"] or covered != value["scored_proteins"] or len(seen) - covered != value["missing_score_proteins"]:
        raise ValueError("C input protein counts disagree")
    return value


def _complete_scores(config_path, inputs, output, manifest, screen_factory=None):
    from esmcapsid.inputs import read_sequences
    from esmcapsid.encoder import choose_device
    from .capsid import load_config
    from .capsid_models import ScreenModel
    from .hallmark import _shared_screen_signature, _screen_batches
    scores = list(table(inputs / "prior_scores.tsv"))
    reused = sum(bool(row["capsid_pred"]) for row in scores)
    if reused == len(scores):
        return scores, manifest["s_model_identity"], 0, reused
    config = load_config(config_path)
    config["device"] = choose_device(config["device"])
    _, namespace = _shared_screen_signature(config, [], None, input_identity=[], cache_root=output)
    release = json.loads((Path(config["s_model"]) / "heads/two_stage_layer16_hardneg/two_stage_config.json").read_text())
    model = hashlib.sha256(json.dumps({"score": namespace, "release": release}, sort_keys=True).encode()).hexdigest()
    if model != manifest["s_model_identity"]:
        # A changed S implementation/settings cannot silently mix with old scores.
        for row in scores:
            for key in ("normal_score", "hardneg_score", "capsid_pred", "processed_aa", "truncated"):
                row[key] = ""
        reused = 0
    records = read_sequences(inputs / "proteins.faa") if scores else []
    by_id = {row["protein_id"]: row for row in scores}
    pending = [record for record in records if not by_id[record.original_id]["capsid_pred"]]
    inferred, screen = 0, None
    try:
        with SequenceCache(output / "s_scores.sqlite", namespace) as cache:
            unique = {protein_key(record.sequence): record for record in pending}
            missing = [record for key, record in unique.items() if key not in cache]
            if missing:
                screen = (screen_factory or ScreenModel)(config)
            for batch in _screen_batches(missing, config):
                normal, hardneg, passed, processed = screen.predict(batch)
                for record, n, h, keep, length in zip(batch, normal, hardneg, passed, processed):
                    cache[protein_key(record.sequence)] = [float(n), float(h), int(keep), int(length)]
                    inferred += 1
                cache.commit()
            for record in pending:
                n, h, keep, length = cache[protein_key(record.sequence)]
                if all("positive_threshold" in release[name] for name in ("normal_head", "hardneg_head")):
                    keep = int(n >= release["normal_head"]["positive_threshold"] and h >= release["hardneg_head"]["positive_threshold"])
                by_id[record.original_id].update(normal_score=n, hardneg_score=h, capsid_pred=keep,
                                                processed_aa=length, truncated=int(length < len(record.sequence)))
    finally:
        if screen is not None:
            screen.close()
    return scores, model, inferred, reused


def run_capsid_input(config_path, inputs, output, screen_factory=None, encoder_factory=None):
    from .capsid import run_capsid
    inputs, output = Path(inputs).resolve(), Path(output).resolve()
    manifest = load_capsid_input(inputs)
    if output.exists() and any(output.iterdir()) and not (output / "run.json").is_file():
        raise ValueError("Refusing to replace an unowned C run")
    output.mkdir(parents=True, exist_ok=True)
    marker = output / "capsid-results.json"
    if marker.is_file():
        marker.unlink()
    write_json(output / "run.json", {"schema": "viotucluster-capsid-run-v1", "status": "running", "input_id": manifest["input_id"]})
    try:
        rows, model, new_s, reused = _complete_scores(config_path, inputs, output, manifest, screen_factory)
        genes = {row["protein_id"]: {"votu_id": row["contig_id"], "gene_start": row["start"],
                 "gene_end": row["end"], "gene_strand": row["strand"], "partial": row["partial"]}
                 for row in table(inputs / "genes.tsv")}
        prepared = {"proteins": inputs / "proteins.faa", "genes": genes,
                    "scores": {row["protein_id"]: row for row in rows},
                    "votu_ids": [row["contig_id"] for row in table(inputs / "contigs.tsv")]}
        result = run_capsid(config_path, output, prepared=prepared, encoder_factory=encoder_factory)
        result.update(input_id=manifest["input_id"], catalog_id=manifest["catalog_id"], s_model_identity=model,
                      new_s_proteins_inferred=new_s, upstream_s_proteins_reused=reused)
        write_json(output / "run.json", result)
        value = {"schema": "viotucluster-capsid-results-v1", "status": "completed",
                 "input_id": manifest["input_id"], "catalog_id": manifest["catalog_id"],
                 "s_model_identity": model, "c_model_identity": result["c_model_identity"], "files": bind_files(output, RESULT_FILES)}
        write_json(marker, value)
        return result
    except BaseException as exc:
        write_json(output / "run.json", {"status": "failed", "input_id": manifest["input_id"], "error": str(exc)})
        raise


def export_capsid_results(source, destination):
    source, destination = Path(source).resolve(), Path(destination).resolve()
    value = json.loads((source / "capsid-results.json").read_text())
    if value.get("status") != "completed" or value.get("schema") != "viotucluster-capsid-results-v1":
        raise ValueError("C results are not complete")
    paths = checked_files(source, value["files"])
    if destination == source:
        return value
    if destination.exists() and any(destination.iterdir()) and not (destination / "capsid-results.json").is_file():
        raise ValueError("Refusing to replace an unowned C results export")
    destination.mkdir(parents=True, exist_ok=True)
    for name, path in paths.items():
        link_input(path, destination / name)
    write_json(destination / "capsid-results.json", value)
    return value


def import_capsid_results(inputs, results, destination):
    import numpy as np
    inputs, results, destination = map(lambda p: Path(p).resolve(), (inputs, results, destination))
    manifest = load_capsid_input(inputs)
    value = json.loads((results / "capsid-results.json").read_text())
    if (value.get("schema") != "viotucluster-capsid-results-v1" or value.get("status") != "completed"
            or value.get("input_id") != manifest["input_id"] or value.get("catalog_id") != manifest["catalog_id"]
            or not value.get("c_model_identity") or not value.get("s_model_identity") or set(value["files"]) != set(RESULT_FILES)):
        raise ValueError("Incomplete C result or result from a different final vOTU catalog")
    paths = checked_files(results, value["files"])
    run = json.loads(paths["run.json"].read_text())
    if (run.get("status") != "completed" or run.get("input_id") != manifest["input_id"]
            or run.get("c_model_identity") != value["c_model_identity"] or run.get("s_model_identity") != value["s_model_identity"]):
        raise ValueError("C model or completion receipts disagree")
    predictions = list(table(paths["capsid_predictions.tsv"]))
    genes = list(table(inputs / "genes.tsv"))
    if len(predictions) != len(genes):
        raise ValueError("C results do not cover every final protein")
    selected = []
    seen = set()
    for gene, row in zip(genes, predictions):
        if row["protein_id"] != gene["protein_id"] or row["internal_id"] in seen or any(row[key] != gene[source] for key, source in
                (("votu_id", "contig_id"), ("gene_start", "start"), ("gene_end", "end"), ("gene_strand", "strand"), ("partial", "partial"))):
            raise ValueError("C protein IDs or coordinates differ")
        seen.add(row["internal_id"])
        if row["capsid_pred"] not in ("0", "1") or any(not math.isfinite(float(row[key])) or not 0 <= float(row[key]) <= 1 for key in ("normal_score", "hardneg_score")):
            raise ValueError("Invalid C returned S scores")
        if row["capsid_pred"] == "1":
            if row["embedding_row"] != str(len(selected)):
                raise ValueError("C embedding rows are not in canonical order")
            selected.append(row)
        elif row["embedding_row"]:
            raise ValueError("An S-negative protein has a C embedding row")
    for name in ("c_embedding_ids.tsv", "capsid_properties.tsv"):
        rows = list(table(paths[name]))
        if len(rows) != len(selected) or any(any(row[key] != expected[key] for key in
                ("internal_id", "protein_id", "votu_id", "embedding_row")) for row, expected in zip(rows, selected)):
            raise ValueError("C property/embedding mapping differs")
    for name in ("c_embeddings.npy", "c_assembly_embeddings.npy"):
        values = np.load(paths[name], mmap_mode="r", allow_pickle=False)
        if values.dtype != np.float32 or values.shape != (len(selected), 1280) or any(not np.isfinite(values[start:start + 4096]).all() for start in range(0, len(values), 4096)):
            raise ValueError("Invalid C embedding shape or numerical values")
    sequences = {record.id: str(record.seq) for record in SeqIO.parse(inputs / "proteins.faa", "fasta")}
    candidates = list(SeqIO.parse(paths["capsid_candidates.faa"], "fasta"))
    if len(candidates) != len(selected) or any(record.id != row["internal_id"] or str(record.seq) != sequences[row["protein_id"]]
                                             for record, row in zip(candidates, selected)):
        raise ValueError("Returned capsid sequences differ from their input proteins")
    def expected_residues():
        if run.get("assembly_heads_used"):
            for protein in selected:
                for position, aa in enumerate(sequences[protein["protein_id"]], 1):
                    yield protein["internal_id"], protein["protein_id"], position, aa
    with gzip.open(paths["capsid_sasa.tsv.gz"], "rt") as handle:
        for expected, residue in zip_longest(expected_residues(), csv.DictReader(handle, delimiter="\t")):
            if expected is None or residue is None or (residue["internal_id"], residue["protein_id"], int(residue["residue_position"]), residue["amino_acid"]) != expected:
                raise ValueError("C residue positions do not cover the full capsid sequences")
            if not math.isfinite(float(residue["assembly_sasa_A2"])) or float(residue["assembly_sasa_A2"]) < 0:
                raise ValueError("Invalid assembly SASA value")
    summaries = list(table(paths["votu_capsid_summary.tsv"]))
    ids = [row["contig_id"] for row in table(inputs / "contigs.tsv")]
    if [row["votu_id"] for row in summaries] != ids:
        raise ValueError("C vOTU summary omits or duplicates a vOTU")
    grouped = {}
    for protein in predictions:
        grouped.setdefault(protein["votu_id"], []).append(protein)
    for row in summaries:
        members = grouped.get(row["votu_id"], [])
        positives = [p["internal_id"] for p in members if p["capsid_pred"] == "1"]
        if int(row["predicted_orfs"]) != len(members) or int(row["capsid_count"]) != len(positives) or row["capsid_ids"] != ";".join(positives):
            raise ValueError("C vOTU summary counts disagree with proteins")
    if destination.exists() and any(destination.iterdir()) and not any((destination / name).is_file() for name in ("capsid-results.json", "run.json")):
        raise ValueError("Refusing to replace an unowned final C directory")
    destination.mkdir(parents=True, exist_ok=True)
    for name, path in paths.items():
        link_input(path, destination / name)
    write_json(destination / "capsid-results.json", value)
    return value


def main(argv=None):
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--input", type=Path, required=True)
    parser.add_argument("--output", type=Path, required=True)
    parser.add_argument("--config", type=Path, required=True)
    parser.add_argument("--export-results", type=Path)
    args = parser.parse_args(argv)
    try:
        result = run_capsid_input(args.config, args.input, args.output)
        if args.export_results:
            export_capsid_results(args.output, args.export_results)
        print(json.dumps(result, indent=2))
        return 0
    except Exception as exc:
        print("C protein branch failed: " + str(exc), file=sys.stderr)
        return 1


if __name__ == "__main__":
    sys.exit(main())
