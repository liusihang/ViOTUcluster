"""Optional capsid stage. Core ViOTUcluster never imports the PLM runtime."""
import csv
import gzip
import json
import os
import shutil
import subprocess
import time
from pathlib import Path


PATH_KEYS = ("s_model", "c_model", "c_adapter", "assembly_heads", "head_plan", "annotation_heads",
             "virsorter_db", "genomad_db", "checkv_db", "viralverify_hmm", "viralverify_table", "shared_hmm_dir")


def load_config(path, require_c=True, require_s=True):
    path = Path(path).resolve()
    config = json.loads(path.read_text())
    for key in PATH_KEYS:
        if config.get(key):
            value = Path(config[key]).expanduser()
            config[key] = str(value if value.is_absolute() else path.parent / value)
    config.setdefault("batch_size", 4)
    config.setdefault("screen_max_tokens", 1022)
    config.setdefault("device", "auto")
    if config["batch_size"] < 1 or config["screen_max_tokens"] < 3:
        raise ValueError("batch_size must be positive and screen_max_tokens at least 3")
    if config["device"] not in ("auto", "cpu", "cuda"):
        raise ValueError("device must be auto, cpu, or cuda")
    assets = {"s_model": ("config.json",)} if require_s else {}
    if require_c:
        assets.update({"c_model": ("config.json",),
                       "c_adapter": ("adapter_config.json", "adapter_model.safetensors")})
    for key, names in assets.items():
        if not config.get(key):
            raise ValueError(f"Missing capsid configuration: {key}")
        for name in names:
            if not (Path(config[key]) / name).is_file():
                raise ValueError(f"Missing {key} file: {Path(config[key]) / name}")
    for key in (["s_model"] if require_s else []) + (["c_model"] if require_c else []):
        if not any((Path(config[key]) / name).is_file() for name in
                   ("model.safetensors", "model.safetensors.index.json", "pytorch_model.bin")):
            raise ValueError(f"Missing encoder weights in {config[key]}")
    if require_c:
        model_config = json.loads((Path(config["c_model"]) / "config.json").read_text())
        if (model_config.get("model_type"), model_config.get("hidden_size"), model_config.get("num_hidden_layers")) != ("esm", 1280, 33):
            raise ValueError("c_model must be the latest ESM2-650M MLM model: esm, 1280 dimensions, 33 layers")
    if require_s:
        head_root = Path(config["s_model"]) / "heads" / "two_stage_layer16_hardneg"
        release = json.loads((head_root / "two_stage_config.json").read_text())
        for name in ("normal_head", "hardneg_head"):
            root = head_root / release[name]["relative_directory"]
            for filename in ("export_config.json", "layer16_binary_mlp_head.pt", "feature_mean.npy", "feature_std.npy"):
                if not (root / filename).is_file():
                    raise ValueError(f"Missing S head asset: {root / filename}")
    if require_c and config.get("assembly_heads"):
        if not config.get("head_plan"):
            raise ValueError("assembly_heads requires head_plan from the saved three-task run")
        plan = json.loads(Path(config["head_plan"]).read_text())
        for task in ("sasa", "diameter", "tnumber"):
            for seed in plan["seeds"]:
                checkpoint = Path(config["assembly_heads"]) / task / f"seed_{seed}" / "Checkpoint.private.pt"
                if not checkpoint.is_file():
                    raise ValueError(f"Missing assembly head: {checkpoint}")
    if require_c and config.get("annotation_heads") and not list(Path(config["annotation_heads"]).glob("*.npz")):
        raise ValueError("annotation_heads contains no portable ESM2 .npz heads")
    return config


def launch_capsid(config_path, viotu_output, timeout=None):
    """Use a separate model Python environment when configured."""
    import sys

    config = load_config(config_path)
    command = [config.get("python", sys.executable), str(Path(__file__).with_name("capsid_cli.py")),
               "--config", str(Path(config_path).resolve()), "--viotu-output", str(Path(viotu_output).resolve())]
    log = Path(viotu_output) / "Log" / "Capsid.log"
    log.parent.mkdir(parents=True, exist_ok=True)
    with log.open("w") as handle:
        subprocess.run(command, stdout=handle, stderr=subprocess.STDOUT, check=True, timeout=timeout)


def _write_table(path, rows, fields):
    path = Path(path)
    temporary = path.with_name(path.name + ".tmp")
    with temporary.open("w", newline="") as handle:
        writer = csv.DictWriter(handle, fields, delimiter="\t", extrasaction="ignore")
        writer.writeheader()
        writer.writerows(rows)
    os.replace(temporary, path)


def _predict_genes(fasta, output, config):
    executable = config.get("prodigal", "prodigal")
    if not shutil.which(executable):
        raise ValueError(f"ORF predictor not found: {executable}; supply --proteins or configure prodigal")
    proteins = output / "proteins.faa"
    with (output / "prodigal.log").open("w") as handle:
        subprocess.run([executable, "-p", "meta", "-i", str(fasta), "-a", str(proteins),
                        "-o", str(output / "genes.gff"), "-f", "gff", "-q"],
                       stdout=handle, stderr=subprocess.STDOUT, check=True)
    genes = {}
    for line in (output / "genes.gff").read_text().splitlines():
        if line.startswith("#") or not line.strip():
            continue
        fields = line.split("\t")
        attrs = dict(item.split("=", 1) for item in fields[8].split(";") if "=" in item)
        genes[attrs["ID"]] = {"votu_id": fields[0], "gene_start": fields[3],
                              "gene_end": fields[4], "gene_strand": fields[6], "partial": attrs.get("partial", "")}
    return proteins, genes


def run_capsid(config_path, output, *, proteins=None, votu_fasta=None, viotu_output=None,
               screen_factory=None, encoder_factory=None, prepared=None):
    import numpy as np
    from esmcapsid.inputs import read_sequences, batch_records
    from esmcapsid.encoder import choose_device
    from .capsid_models import ScreenModel, ESM2CapsidEncoder, AssemblyHeads, AnnotationHeads

    config = load_config(config_path, require_s=prepared is None)
    config["device"] = choose_device(config["device"])
    output = Path(output).resolve()
    if prepared is not None and output.exists() and any(output.iterdir()) and not (output / "run.json").is_file():
        raise ValueError("Refusing to replace an unowned capsid output directory")
    output.mkdir(parents=True, exist_ok=prepared is not None)
    summary = {"status": "running", "model_c": "ESM2-650M + capsid MLM + LoRA", "config": config,
               "sequence_representation": "raw block 33, residue-only mean, 1280 dimensions",
               "assembly_representation": "raw block 28, full sequence, special tokens excluded"}
    started = time.monotonic()
    screen = encoder = None
    rows = []
    try:
        genes = prepared["genes"] if prepared is not None else {}
        if prepared is not None:
            proteins = prepared["proteins"]
        elif votu_fasta is not None:
            proteins, genes = _predict_genes(Path(votu_fasta), output, config)
        records = read_sequences(Path(proteins)) if Path(proteins).stat().st_size else []
        if not records and votu_fasta is None and prepared is None:
            raise ValueError("Protein input is empty")
        for record in records:
            row = {"protein_id": record.original_id, "internal_id": record.internal_id, "aa_length": len(record.sequence),
                   "input_status": record.issue or "valid", "votu_id": "", "gene_start": "", "gene_end": "",
                   "gene_strand": "", "partial": "", "capsid_pred": "", "normal_score": "", "hardneg_score": "",
                   "screen_processed_aa": "", "screen_truncated": "", "embedding_row": ""}
            attrs = dict(item.strip().split("=", 1) for item in record.header.split("#")[-1].split(";") if "=" in item)
            row.update(genes.get(record.original_id if prepared is not None else attrs.get("ID"), {}))
            rows.append(row)
        by_id = {row["internal_id"]: row for row in rows}
        valid = [record for record in records if not record.issue]
        if records and not valid:
            raise ValueError("No valid protein sequences in input")
        selected = []
        if prepared is not None:
            for record in valid:
                evidence = prepared["scores"][record.original_id]
                by_id[record.internal_id].update({"normal_score": float(evidence["normal_score"]),
                    "hardneg_score": float(evidence["hardneg_score"]), "capsid_pred": int(evidence["capsid_pred"]),
                    "screen_processed_aa": int(evidence["processed_aa"]), "screen_truncated": int(evidence["truncated"])})
                if int(evidence["capsid_pred"]):
                    selected.append(record)
        elif valid:
            screen = (screen_factory or ScreenModel)(config)
            for batch in batch_records(valid, config["batch_size"]):
                normal, hardneg, passed, lengths = screen.predict(batch)
                for record, n, h, keep, length in zip(batch, normal, hardneg, passed, lengths):
                    by_id[record.internal_id].update({"normal_score": float(n), "hardneg_score": float(h),
                        "capsid_pred": int(keep), "screen_processed_aa": int(length),
                        "screen_truncated": int(length < len(record.sequence))})
                    if keep:
                        selected.append(record)
            screen.close()
            screen = None
        with (output / "capsid_candidates.faa.tmp").open("w") as handle:
            for record in selected:
                handle.write(f">{record.internal_id} {record.header}\n{record.sequence}\n")
        os.replace(output / "capsid_candidates.faa.tmp", output / "capsid_candidates.faa")
        from .capsid_cache import CharacterizationCache
        cache = CharacterizationCache(config, output / "Cache", encoder_factory or ESM2CapsidEncoder)
        features33 = np.lib.format.open_memmap(output / "c_embeddings.tmp.npy", mode="w+", dtype=np.float32,
                                             shape=(len(selected), 1280)) if selected else np.empty((0, 1280), np.float32)
        features28 = np.lib.format.open_memmap(output / "c_assembly_embeddings.tmp.npy", mode="w+", dtype=np.float32,
                                             shape=(len(selected), 1280)) if selected else np.empty((0, 1280), np.float32)
        property_rows, embedding_rows = [], []
        offset = 0
        with gzip.open(output / "capsid_sasa.tsv.tmp.gz", "wt") as sasa_handle:
            sasa_writer = csv.writer(sasa_handle, delimiter="\t")
            sasa_writer.writerow(["internal_id", "protein_id", "residue_position", "amino_acid", "assembly_sasa_A2"])
            for record, prediction in cache.predictions(selected):
                features33[offset] = prediction["pooled33"]
                features28[offset] = prediction["pooled28"]
                by_id[record.internal_id]["embedding_row"] = offset
                embedding_rows.append({"embedding_row": offset, "internal_id": record.internal_id,
                                       "protein_id": record.original_id, "votu_id": by_id[record.internal_id]["votu_id"]})
                property_rows.append({**embedding_rows[-1], **prediction["properties"]})
                sasa_writer.writerows((record.internal_id, record.original_id, position, aa, float(area))
                    for position, (aa, area) in enumerate(zip(record.sequence, prediction["sasa"]), 1))
                offset += 1
        os.replace(output / "capsid_sasa.tsv.tmp.gz", output / "capsid_sasa.tsv.gz")
        if selected:
            features33.flush()
            features28.flush()
            del features33, features28
            os.replace(output / "c_embeddings.tmp.npy", output / "c_embeddings.npy")
            os.replace(output / "c_assembly_embeddings.tmp.npy", output / "c_assembly_embeddings.npy")
        else:
            np.save(output / "c_embeddings.npy", features33)
            np.save(output / "c_assembly_embeddings.npy", features28)
        fields = ["protein_id", "internal_id", "votu_id", "gene_start", "gene_end", "gene_strand", "partial",
                  "aa_length", "input_status", "capsid_pred", "normal_score", "hardneg_score",
                  "screen_processed_aa", "screen_truncated", "embedding_row"]
        _write_table(output / "capsid_predictions.tsv", rows, fields)
        _write_table(output / "c_embedding_ids.tsv", embedding_rows, ["embedding_row", "internal_id", "protein_id", "votu_id"])
        property_fields = ["internal_id", "protein_id", "votu_id", "embedding_row", "assembly_status",
                           "short_axis_nm", "t_number", "t_number_score"]
        property_fields.extend(field for task in cache.annotation_names for field in (task + "_pred", task + "_score"))
        _write_table(output / "capsid_properties.tsv", property_rows, property_fields)
        if votu_fasta is not None or prepared is not None:
            from Bio import SeqIO
            summaries = []
            grouped = {}
            for row in rows:
                grouped.setdefault(row["votu_id"], []).append(row)
            votu_ids = prepared["votu_ids"] if prepared is not None else [r.id for r in SeqIO.parse(str(votu_fasta), "fasta")]
            for votu_id in votu_ids:
                members = grouped.get(votu_id, [])
                capsids = [row for row in members if row["capsid_pred"] == 1]
                summaries.append({"votu_id": votu_id, "predicted_orfs": len(members), "capsid_count": len(capsids),
                                  "capsid_ids": ";".join(row["internal_id"] for row in capsids)})
            _write_table(output / "votu_capsid_summary.tsv", summaries,
                         ["votu_id", "predicted_orfs", "capsid_count", "capsid_ids"])
            if viotu_output:
                abundance = Path(viotu_output) / "Summary" / "vOTU" / "vOTU.Abundance.csv"
                if abundance.is_file():
                    import pandas as pd
                    table = pd.read_csv(abundance, index_col=0)
                    if not table.index.is_unique:
                        raise ValueError("vOTU abundance IDs are not unique")
                    annotated = pd.DataFrame(summaries).set_index("votu_id")
                    if set(table.index) != set(annotated.index):
                        raise ValueError("vOTU abundance IDs do not match the input vOTU FASTA")
                    annotated.join(table).to_csv(output / "votu_capsid_abundance.csv")
        summary.update({"status": "completed", "input_count": len(records), "valid_count": len(valid),
                        "candidate_count": len(selected), "embedding_dimension": 1280,
                        "assembly_heads_used": bool(config.get("assembly_heads")), "annotation_heads_used": bool(config.get("annotation_heads")),
                        "c_model_identity": cache.model_identity, "new_c_proteins_inferred": cache.inferred,
                        "c_duplicate_inferences_avoided": len(selected) - cache.inferred,
                        "s_scores_reused": len(valid) if prepared is not None else 0,
                        "elapsed_seconds": round(time.monotonic() - started, 3)})
        return summary
    except Exception as exc:
        summary.update({"status": "failed", "error": str(exc)})
        raise
    finally:
        for model in (screen, encoder):
            if model is not None:
                model.close()
        from .shared_io import write_json
        write_json(output / "run.json", summary)
