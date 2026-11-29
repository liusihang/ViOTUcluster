"""ESMCapsid-S hallmark evidence on contigs before viral candidate selection."""
import argparse
import csv
import hashlib
import json
import subprocess
import sys
import time
from pathlib import Path


def _shared_screen_signature(config, inputs, shared_genes, input_identity=None, cache_root=None):
    from ViOTUcluster.shared_hmm import file_digest
    from ViOTUcluster.capsid_models import ScreenModel
    from esmcapsid import encoder, heads as head_module, inputs as input_module
    import inspect
    import importlib.metadata
    model = Path(config["s_model"])
    assets = [p for p in model.iterdir() if p.is_file() and p.suffix in (".json", ".py", ".safetensors", ".bin")]
    heads = model / "heads/two_stage_layer16_hardneg"
    release = json.loads((heads / "two_stage_config.json").read_text())
    assets.append(heads / "two_stage_config.json")
    for name in ("normal_head", "hardneg_head"):
        folder = heads / release[name]["relative_directory"]
        assets += [folder / filename for filename in ("export_config.json", "layer16_binary_mlp_head.pt",
                                                       "feature_mean.npy", "feature_std.npy")]
    fingerprint_file = Path(cache_root) / "asset-fingerprints.json" if cache_root else None
    fingerprints = json.loads(fingerprint_file.read_text()) if fingerprint_file and fingerprint_file.is_file() else {}
    asset_ids = []
    for path in sorted(assets):
        stat = [path.stat().st_size, path.stat().st_mtime_ns]
        key = str(path.resolve())
        previous = fingerprints.get(key, {})
        digest = previous.get("sha256") if previous.get("stat") == stat else None
        digest = digest or file_digest(path)
        fingerprints[key] = {"stat": stat, "sha256": digest}
        asset_ids.append((str(path.relative_to(model)), digest))
    if fingerprint_file:
        from ViOTUcluster.shared_io import write_json
        write_json(fingerprint_file, fingerprints)
    value = {"assets": asset_ids,
             "device": config["device"], "batch_size": config["batch_size"], "tokens": config["screen_max_tokens"],
             "batching": {"length_sorted": True, "token_budget": config.get("screen_token_budget")},
             "shared_root": None if input_identity is not None else str(Path(shared_genes).resolve()),
             "implementation": file_digest(__file__) + hashlib.sha256(inspect.getsource(ScreenModel).encode()).hexdigest(),
             "screening_toolkit": [file_digest(module.__file__) for module in (encoder, head_module, input_module)],
             "runtime": {name: importlib.metadata.version(name) for name in ("torch", "transformers")},
             "inputs": input_identity if input_identity is not None else
                [(p.stem, file_digest(p), file_digest(Path(shared_genes) / p.stem / "proteins.faa"),
                  file_digest(Path(shared_genes) / p.stem / "genes.tsv")) for p in inputs]}
    run_signature = hashlib.sha256(json.dumps(value, sort_keys=True).encode()).hexdigest()
    # Score reuse depends on the encoder/heads and preprocessing, whereas a
    # changed positive threshold only needs to reinterpret the saved scores.
    score_identity = {key: item for key, item in value.items() if key not in ("inputs", "shared_root")}
    score_identity["assets"] = [item for item in value["assets"] if Path(item[0]).name != "two_stage_config.json"]
    return run_signature, score_identity


def read_hallmark_counts(path):
    counts = {}
    if path is None:
        return counts
    with Path(path).open() as handle:
        reader = csv.DictReader(handle, delimiter="\t")
        if not {"contig_id", "capsid_count"}.issubset(reader.fieldnames or []):
            raise ValueError(f"Hallmark table needs contig_id and capsid_count: {path}")
        for row in reader:
            name = row["contig_id"]
            count = int(row["capsid_count"])
            if name in counts or count < 0:
                raise ValueError(f"Duplicate contig or negative hallmark count: {name}")
            counts[name] = count
    return counts


def launch_hallmark(config_path, input_dir, viotu_output, timeout=None, shared_genes=None, threads=None):
    from ViOTUcluster.capsid import load_config

    config = load_config(config_path, require_c=False)
    command = [config.get("python", sys.executable), str(Path(__file__).resolve()),
               "--config", str(Path(config_path).resolve()), "--input", str(Path(input_dir).resolve()),
               "--output", str(Path(viotu_output).resolve())]
    if shared_genes is not None:
        command += ["--shared-genes", str(Path(shared_genes).resolve())]
    import os
    env = os.environ.copy()
    source = str(Path(__file__).resolve().parent.parent)
    env["PYTHONPATH"] = source + os.pathsep + env.get("PYTHONPATH", "")
    if threads:
        for key in ("OMP_NUM_THREADS", "MKL_NUM_THREADS", "OPENBLAS_NUM_THREADS"):
            env[key] = str(threads)
    log = Path(viotu_output) / "Log" / "Capsid_Hallmark.log"
    log.parent.mkdir(parents=True, exist_ok=True)
    with log.open("w") as handle:
        subprocess.run(command, stdout=handle, stderr=subprocess.STDOUT, check=True, timeout=timeout, env=env)


def run_hallmark(config_path, input_dir, output_dir, screen_factory=None, shared_genes=None,
                 exchange_input=None, sample_callback=None):
    from Bio import SeqIO
    from esmcapsid.encoder import choose_device
    from esmcapsid.inputs import read_sequences, batch_records
    from ViOTUcluster.capsid import load_config, _predict_genes, _write_table
    from ViOTUcluster.capsid_models import ScreenModel

    config = load_config(config_path, require_c=False)
    config["device"] = choose_device(config["device"])
    exchange = None
    if exchange_input is not None:
        from .screen_exchange import load_screen_input, _inside
        exchange = load_screen_input(exchange_input)
        inputs = []
        samples = [(row["sample"], row) for row in exchange["samples"]]
    else:
        inputs = sorted(path for path in Path(input_dir).iterdir()
                        if path.is_file() and path.suffix.lower() in (".fa", ".fasta", ".fna"))
        samples = [(path.stem, path) for path in inputs]
    if not samples:
        raise ValueError(f"No contig FASTA inputs: {input_dir}")
    output_dir = Path(output_dir).resolve()
    summary_root = output_dir / "Hallmark"
    summary_root.mkdir(parents=True, exist_ok=True)
    started = time.monotonic()
    summary = {"status": "running", "model": "ESMCapsid-S", "s_model": config["s_model"],
               "input_stage": "all length-filtered contigs, before viral selection", "samples": []}
    receipt = summary_root / "run.json"
    score_identity = None
    if shared_genes is not None or exchange is not None:
        signature, score_identity = _shared_screen_signature(config, inputs, shared_genes,
            exchange["samples"] if exchange else None, summary_root)
        model_identity = hashlib.sha256(json.dumps({"score": score_identity,
            "release": json.loads((Path(config["s_model"]) / "heads/two_stage_layer16_hardneg/two_stage_config.json").read_text())},
            sort_keys=True).encode()).hexdigest()
        summary["model_identity"] = model_identity
        if receipt.is_file():
            previous = json.loads(receipt.read_text())
            expected = [output_dir / "SeprateFile" / p.stem / "RoughViralPrediction/esmcapsid" / name
                        for p in inputs for name in ("protein_scores.tsv", "contig_hallmarks.tsv")] if exchange is None else [
                        output_dir / "SeprateFile" / sample / "RoughViralPrediction/esmcapsid" / name
                        for sample, _ in samples for name in ("protein_scores.tsv", "contig_hallmarks.tsv")]
            if previous.get("status") == "completed" and previous.get("signature") == signature and all(p.is_file() for p in expected):
                previous.update(cache_reused=True, new_proteins_inferred=0)
                receipt.write_text(json.dumps(previous, indent=2) + "\n")
                return previous
        summary["signature"] = signature
    receipt.write_text(json.dumps(summary, indent=2) + "\n")
    screen = None
    cache = {}
    score_cache = None
    if score_identity is not None:
        from ViOTUcluster.shared_io import SequenceCache
        score_cache = cache = SequenceCache(summary_root / "protein_scores.sqlite", score_identity)
    release = json.loads((Path(config["s_model"]) / "heads/two_stage_layer16_hardneg/two_stage_config.json").read_text())
    thresholds = ({name: float(release[name]["positive_threshold"]) for name in ("normal_head", "hardneg_head")}
                  if all("positive_threshold" in release[name] for name in ("normal_head", "hardneg_head")) else None)
    summary["thresholds"] = thresholds
    valid_count = 0
    inferred_count = 0
    def score_key(sequence):
        return hashlib.sha256(sequence.encode()).hexdigest() if score_cache is not None else sequence
    try:
        for sample, fasta in samples:
            # Match the existing viralprediction.py / cross-validation sample names.
            root = output_dir / "SeprateFile" / sample / "RoughViralPrediction" / "esmcapsid"
            root.mkdir(parents=True, exist_ok=True)
            contigs = {}
            if exchange is not None:
                with _inside(exchange_input, fasta["files"]["contigs.tsv"]["path"]).open() as handle:
                    contig_rows = [(row["contig_id"], int(row["length_bp"])) for row in csv.DictReader(handle, delimiter="\t")]
            else:
                contig_rows = [(record.id, len(record.seq)) for record in SeqIO.parse(str(fasta), "fasta")]
            for name, length in contig_rows:
                if name in contigs:
                    raise ValueError(f"Duplicate contig ID in {sample}: {name}")
                contigs[name] = {"contig_id": name, "length_bp": length,
                    "capsid_count": 0, "max_normal_score": "", "max_hardneg_score": "", "capsid_protein_ids": []}
            if exchange is not None:
                proteins = _inside(exchange_input, fasta["files"]["proteins.faa"]["path"])
                with _inside(exchange_input, fasta["files"]["genes.tsv"]["path"]).open() as handle:
                    genes = {row["protein_id"]: {"votu_id": row["contig_id"], "gene_start": row["start"],
                        "gene_end": row["end"], "gene_strand": row["strand"], "partial": row["partial"]}
                        for row in csv.DictReader(handle, delimiter="\t")}
            elif shared_genes is None:
                proteins, genes = _predict_genes(fasta, root, config)
            else:
                from ViOTUcluster.shared_genes import read_gene_table, validate_bundle
                bundle = Path(shared_genes) / sample
                validate_bundle(bundle, fasta)
                proteins = bundle / "proteins.faa"
                genes = {row["protein_id"]: {"votu_id": row["contig_id"],
                    "gene_start": row["start"], "gene_end": row["end"],
                    "gene_strand": row["strand"], "partial": row["partial"]} for row in read_gene_table(bundle)}
            records = read_sequences(proteins) if proteins.stat().st_size else []
            scores = []
            valid = []
            by_id = {}
            for record in records:
                attrs = dict(item.strip().split("=", 1) for item in record.header.split("#")[-1].split(";") if "=" in item)
                gene = genes.get(record.original_id if shared_genes is not None or exchange is not None else attrs.get("ID"))
                if gene is None or gene["votu_id"] not in contigs:
                    raise ValueError(f"ORF has no source contig mapping: {record.original_id}")
                row = {"protein_id": record.original_id, "contig_id": gene["votu_id"],
                    "gene_start": gene["gene_start"], "gene_end": gene["gene_end"],
                    "gene_strand": gene["gene_strand"], "partial": gene["partial"],
                    "aa_length": len(record.sequence), "input_status": record.issue or "valid",
                    "normal_score": "", "hardneg_score": "", "capsid_pred": "",
                    "processed_aa": "", "truncated": ""}
                scores.append(row)
                by_id[record.internal_id] = row
                if not record.issue:
                    valid.append(record)
            unique = {score_key(record.sequence): record for record in valid if score_key(record.sequence) not in cache}
            if unique and screen is None:
                screen = (screen_factory or ScreenModel)(config)
            valid_count += len(valid)
            for batch in _screen_batches(list(unique.values()), config):
                normal, hardneg, passed, lengths = screen.predict(batch)
                for record, n, h, keep, length in zip(batch, normal, hardneg, passed, lengths):
                    cache[score_key(record.sequence)] = (float(n), float(h), int(keep), int(length))
                    inferred_count += 1
            for record in valid:
                n, h, keep, length = cache[score_key(record.sequence)]
                if thresholds is not None:
                    keep = int(n >= thresholds["normal_head"] and h >= thresholds["hardneg_head"])
                row = by_id[record.internal_id]
                row.update({"normal_score": n, "hardneg_score": h, "capsid_pred": keep,
                            "processed_aa": length, "truncated": int(length < len(record.sequence))})
                contig = contigs[row["contig_id"]]
                contig["max_normal_score"] = max(n, contig["max_normal_score"] or 0.0)
                contig["max_hardneg_score"] = max(h, contig["max_hardneg_score"] or 0.0)
                if keep:
                    contig["capsid_count"] += 1
                    contig["capsid_protein_ids"].append(record.original_id)
            for row in contigs.values():
                row["capsid_protein_ids"] = ";".join(row["capsid_protein_ids"])
            _write_table(root / "protein_scores.tsv", scores,
                         ["protein_id", "contig_id", "gene_start", "gene_end", "gene_strand", "partial",
                          "aa_length", "input_status", "normal_score", "hardneg_score", "capsid_pred", "processed_aa", "truncated"])
            _write_table(root / "contig_hallmarks.tsv", contigs.values(),
                         ["contig_id", "length_bp", "capsid_count", "max_normal_score", "max_hardneg_score", "capsid_protein_ids"])
            summary["samples"].append({"sample": sample, "input_contigs": len(contigs), "orfs": len(records),
                "capsid_contigs": sum(row["capsid_count"] > 0 for row in contigs.values()),
                "capsid_orfs": sum(row["capsid_count"] for row in contigs.values()),
                "hallmark_table": str(root / "contig_hallmarks.tsv"),
                "protein_source": str(proteins), "shared_genes": shared_genes is not None or exchange is not None})
            receipt.write_text(json.dumps(summary, indent=2) + "\n")
            if score_cache is not None:
                score_cache.commit()
            if sample_callback is not None:
                sample_callback(sample, summary["model_identity"])
        summary.update({"status": "completed", "elapsed_seconds": round(time.monotonic() - started, 3),
                        "unique_proteins_inferred": inferred_count, "duplicate_inferences_avoided": valid_count - inferred_count,
                        "cache_reused": False, "new_proteins_inferred": inferred_count})
        return summary
    except Exception as exc:
        summary.update({"status": "failed", "error": str(exc)})
        raise
    finally:
        if score_cache is not None:
            score_cache.close()
        if screen is not None:
            screen.close()
        receipt.write_text(json.dumps(summary, indent=2) + "\n")


def _screen_batches(records, config):
    """Bound padded tokens while keeping output rows in their original order."""
    limit = config["screen_max_tokens"]
    size = config["batch_size"]
    budget = config.get("screen_token_budget", size * (limit + 2))
    if not isinstance(budget, int) or budget < 3:
        raise ValueError("screen_token_budget must be an integer >= 3")
    ordered = sorted(records, key=lambda record: min(len(record.sequence), limit))
    batch = []
    for record in ordered:
        length = min(len(record.sequence), limit) + 2
        if length > budget:
            raise ValueError("screen_token_budget is smaller than a processed protein")
        if batch and (len(batch) >= size or (len(batch) + 1) * length > budget):
            yield batch
            batch = []
        batch.append(record)
    if batch:
        yield batch


def main(argv=None):
    parser = argparse.ArgumentParser(description="Discover capsid hallmarks on contigs with unchanged ESMCapsid-S")
    parser.add_argument("--config", type=Path, required=True)
    parser.add_argument("--input", type=Path, help="Directory of contigs, before viral selection")
    parser.add_argument("--output", type=Path, help="ViOTUcluster output directory")
    parser.add_argument("--shared-genes", type=Path, help="Explicit per-sample shared Pyrodigal-gv bundles")
    parser.add_argument("--check", action="store_true", help="Check S assets; C is not required")
    args = parser.parse_args(argv)
    try:
        if args.check:
            from ViOTUcluster.capsid import load_config
            config = load_config(args.config, require_c=False)
            print(json.dumps({"status": "ready", "s_model": config["s_model"]}))
            return 0
        if args.input is None or args.output is None:
            parser.error("--input and --output are required unless using --check")
        print(json.dumps(run_hallmark(args.config, args.input, args.output, shared_genes=args.shared_genes), indent=2))
        return 0
    except Exception as exc:
        print(f"ESMCapsid-S hallmark discovery failed: {exc}", file=sys.stderr)
        return 1


if __name__ == "__main__":
    sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
    sys.exit(main())
