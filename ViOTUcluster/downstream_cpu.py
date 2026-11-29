"""Final quality, taxonomy and strict CheckM TPM as independent CPU tasks."""
import argparse
import csv
import hashlib
import inspect
import json
import os
from pathlib import Path
import sys

from Bio import SeqIO

from .discovery import preflight, _native_step
from .discovery_executor import Task
from .downstream_catalog import load_catalog, find_reads
from .downstream_state import checkpoint, table, write_table, cpu_env, binary_stamp, read_stamp
from .shared_genes import prepare_genes, predictor_namespace
from .shared_io import SequenceCache, file_digest, link_input, write_json


def _representatives(root):
    return {row["votu_id"]: row for row in table(root / "Summary/vOTU/vOTU_members.tsv") if row["representative"] == "1"}


def _gene_definitions(bundle):
    from itertools import zip_longest
    grouped = {}
    for row, protein in zip_longest(table(bundle / "genes.tsv"), SeqIO.parse(bundle / "proteins.faa", "fasta")):
        if row is None or protein is None or row["protein_id"] != protein.id:
            raise ValueError("Public proteins and gene definitions disagree")
        values = [row[key] for key in ("gene_index", "start", "end", "strand", "partial", "start_type", "rbs_motif", "rbs_spacer", "genetic_code", "gc_cont")]
        values.append(hashlib.sha256(str(protein.seq).encode()).hexdigest())
        grouped.setdefault(row["contig_id"], []).append(values)
    return grouped


def _source_contexts(root, catalog, config):
    """Only unchanged DNA and the same gene definition can inherit evidence."""
    sequences = {r.id: hashlib.sha256(str(r.seq).upper().encode()).hexdigest() for r in SeqIO.parse(root / "Summary/vOTU/vOTU.fasta", "fasta")}
    contexts, signatures = {}, {}
    current = catalog["genes"]["signature"]
    final_definitions = _gene_definitions(root / "Downstream/Genes")
    grouped = {}
    for votu, member in _representatives(root).items():
        if member["source_kind"] != "contig":
            continue
        sample, original = member["source_sample"], member["source_contig"]
        grouped.setdefault(sample, {}).setdefault(original, []).append(votu)
    for sample, wanted in grouped.items():
        bundle = root / "SharedGenes" / sample
        previous = json.loads((bundle / "genes.json").read_text())
        if any(previous.get("signature", {}).get(key) != current.get(key) for key in
               ("pyrodigal_gv", "pyrodigal", "meta", "mask", "coordinate_policy")):
            continue
        original_definitions = _gene_definitions(bundle)
        for record in SeqIO.parse(bundle / "contigs.fna", "fasta"):
            if record.id in wanted:
                digest = hashlib.sha256(str(record.seq).upper().encode()).hexdigest()
                for votu in wanted[record.id]:
                    if digest == sequences[votu] and original_definitions.get(record.id, []) == final_definitions.get(votu, []):
                        contexts[votu] = (sample, record.id)
    for sample in {sample for sample, _ in contexts.values()}:
        for tool in ("genomad", "checkv"):
            marker = root / "Discovery" / sample / tool / "shared_step.json"
            if marker.is_file():
                value = json.loads(marker.read_text())
                if value.get("status") == "completed" and value.get("signature", {}).get("native") == config["_native_signatures"][tool]:
                    signatures[sample, tool] = value
    return contexts, signatures


def final_quality(root, catalog, config, paths, threads, commands):
    folder = root / "Downstream/Quality"
    output = root / "Summary/vOTU/vOTU_CheckRes/quality_summary.tsv"
    output.parent.mkdir(parents=True, exist_ok=True)
    fasta, genes = root / "Summary/vOTU/vOTU.fasta", root / "Downstream/Genes"
    contexts, receipts = _source_contexts(root, catalog, config)
    names = [r.id for r in SeqIO.parse(fasta, "fasta")]
    source = None
    # CheckV's HMM search context is preserved: do not transplant a row from
    # a different protein target multiset, even for an unchanged contig.
    samples = {sample for sample, _ in contexts.values()}
    if len(contexts) == len(names) and len(samples) == 1:
        sample = next(iter(samples))
        candidate = root / "Discovery" / sample / "candidates.fasta"
        quality = root / "Discovery" / sample / "checkv/quality_summary.tsv"
        original_names = {original for _, original in contexts.values()}
        receipt = receipts.get((sample, "checkv"), {})
        if (candidate.is_file() and quality.is_file() and receipt.get("outputs", {}).get("quality_summary.tsv") == file_digest(quality)
                and {r.id for r in SeqIO.parse(candidate, "fasta")} == original_names):
            source = quality
    signature = {"catalog_id": catalog["catalog_id"], "native": config["_native_signatures"]["checkv"],
                 "source": [str(source), file_digest(source)] if source else None, "code": file_digest(__file__)}
    def action():
        if not names:
            write_table(output, [], ["contig_id", "contig_length", "provirus", "proviral_length", "gene_count", "viral_genes", "host_genes",
                                     "checkv_quality", "miuvig_quality", "completeness", "completeness_method", "contamination", "kmer_freq", "warnings"])
            return {"reused_genomes": 0, "new_checkv_genomes": 0}
        if source:
            rows = {row["contig_id"]: row for row in table(source)}
            result = [dict(rows[contexts[name][1]], contig_id=name) for name in names]
            write_table(output, result, list(result[0]))
            return {"reused_genomes": len(names), "new_checkv_genomes": 0, "source": str(source),
                    "reuse_scope": "identical complete candidate DNA/protein multiset; IDs remapped"}
        native = folder / "native"
        args = ["end_to_end", str(fasta), str(native), "-t", str(threads), "-d", str(paths["checkv"])]
        _native_step("checkv", genes, native, args,
                     {"selected": file_digest(fasta), "genes": file_digest(genes / "proteins.faa"), "native": config["_native_signatures"]["checkv"]},
                     ["quality_summary.tsv"], threads, commands=commands)
        link_input(native / "quality_summary.tsv", output)
        return {"reused_genomes": 0, "new_checkv_genomes": len(names), "gene_prediction_calls": 0,
                "reason": "final candidate/protein context changed"}
    return checkpoint(folder, "quality", signature, action, [output])


def final_taxonomy(root, catalog, config, paths, threads, commands):
    from .format_taxonomy import format_taxonomy
    folder = root / "Downstream/Taxonomy"
    folder.mkdir(parents=True, exist_ok=True)
    fasta = root / "Summary/vOTU/vOTU.fasta"
    output = root / "Summary/vOTU/vOTU.Taxonomy.csv"
    contexts, receipts = _source_contexts(root, catalog, config)
    records = list(SeqIO.parse(fasta, "fasta"))
    reused, source_hashes, source_rows = {}, {}, {}
    for votu, (sample, original) in contexts.items():
        if (sample, "genomad") not in receipts:
            continue
        annotation = root / "Discovery" / sample / "genomad" / (sample + "_annotate")
        marker = annotation / "shared_gene_input.json"
        taxonomy = annotation / (sample + "_taxonomy.tsv")
        if not marker.is_file() or not taxonomy.is_file():
            continue
        receipt = json.loads(marker.read_text())
        settings = receipt.get("signature", {})
        bundle = root / "SharedGenes" / sample
        if (receipt.get("status") != "completed" or settings.get("sensitivity") != 4.2
                or settings.get("conservative_taxonomy") or settings.get("proteins") != file_digest(bundle / "proteins.faa")
                or settings.get("genes") != file_digest(bundle / "genes.tsv")):
            continue
        if sample not in source_rows:
            source_hashes[str(taxonomy)] = file_digest(taxonomy)
            source_rows[sample] = {row["seq_name"]: row for row in table(taxonomy)}
        row = source_rows[sample].get(original)
        # A completed annotation intentionally omits sequences without a
        # taxonomically informative marker; that absence is reusable too.
        reused[votu] = dict(row or {"seq_name": original, "lineage": ""}, seq_name=votu)
    signature = {"catalog_id": catalog["catalog_id"], "native": config["_native_signatures"]["genomad"],
                 "source_tables": source_hashes, "format": file_digest(Path(__file__).with_name("format_taxonomy.py")), "code": file_digest(__file__)}
    def action():
        missing = [r for r in records if r.id not in reused]
        rows = dict(reused)
        if missing:
            subset = folder / "missing.fasta"
            with subset.open("w") as handle:
                SeqIO.write(missing, handle, "fasta")
            bundle = folder / "Genes"
            with SequenceCache(root / "SharedGenes/sequence_cache.sqlite", predictor_namespace()) as cache:
                prepare_genes(subset, bundle, cache, threads, allow_empty=True)
            if (bundle / "proteins.faa").stat().st_size:
                native = folder / "native"
                commands.run([sys.executable, "-m", "ViOTUcluster.downstream_cpu", "annotate", "--genes", str(bundle), "--fasta", str(subset),
                              "--output", str(native), "--database", str(paths["genomad"]), "--threads", str(threads)], folder / "annotate.log", cpu_env(threads))
                rows.update({row["seq_name"]: row for row in table(native / "missing_annotate/missing_taxonomy.tsv")})
        lineage = folder / "taxonomy.tsv"
        write_table(lineage, [rows[record.id] for record in records if record.id in rows and rows[record.id].get("lineage")], ["seq_name", "lineage"])
        if records:
            # Supply the final ID set independently of abundance so this task
            # remains parallel and keeps the existing Unclassified_virus rows.
            ids = folder / "catalog_ids.csv"
            with ids.open("w", newline="") as handle:
                writer = csv.writer(handle)
                writer.writerow(["OTU"])
                writer.writerows([record.id] for record in records)
            format_taxonomy(str(lineage), str(output), str(ids))
        else:
            from .format_taxonomy import LEVELS
            write_table(output, [], ["OTU"] + LEVELS)
        return {"reused_genomes": len(reused), "new_annotated_genomes": len(missing), "gene_prediction_calls": 0}
    return checkpoint(folder, "taxonomy", signature, action, [output])


def bwa_index(root, catalog, threads, commands):
    folder = root / "Downstream/Abundance"
    folder.mkdir(parents=True, exist_ok=True)
    prefix = folder / "index"
    fasta = root / "Summary/vOTU/vOTU.fasta"
    signature = {"fasta": file_digest(fasta), "bwa": binary_stamp("bwa")}
    outputs = [Path(str(prefix) + "." + ext) for ext in ("amb", "ann", "bwt", "pac", "sa")]
    def action():
        commands.run(["bwa", "index", "-b", "100000000", "-p", str(prefix), str(fasta)], folder / "index.log", cpu_env(threads))
    return checkpoint(folder, "index", signature, action, outputs)


def sample_coverage(root, catalog, raw, sample, config, threads, commands):
    folder = root / "Downstream/Abundance" / sample
    folder.mkdir(parents=True, exist_ok=True)
    reads = find_reads(raw, sample)
    bam = folder / "alignment.bam"
    tools = {name: binary_stamp(name) for name in ("bwa", "sambamba")}
    alignment = {"reference_sha256": file_digest(root / "Summary/vOTU/vOTU.fasta"), "reads": [read_stamp(p) for p in reads],
                 "tools": tools, "code": hashlib.sha256(inspect.getsource(sample_coverage).encode()).hexdigest()}
    prefix = root / "Downstream/Abundance/index"
    def align():
        env = cpu_env(1)
        if threads >= 3:
            commands.pipeline([["bwa", "mem", "-t", str(threads - 2), str(prefix)] + list(map(str, reads)),
                               ["sambamba", "view", "-S", "-f", "bam", "-t", "1", "/dev/stdin"],
                               ["sambamba", "sort", "-t", "1", "-o", str(bam), "/dev/stdin"]], folder / "alignment.log", env)
        else:
            sam, unsorted = folder / "alignment.sam", folder / "unsorted.bam"
            commands.run(["bwa", "mem", "-t", str(threads), str(prefix)] + list(map(str, reads)), sam, env)
            commands.run(["sambamba", "view", "-S", "-f", "bam", "-t", str(threads), "-o", str(unsorted), str(sam)], folder / "view.log", env)
            commands.run(["sambamba", "sort", "-t", str(threads), "-o", str(bam), str(unsorted)], folder / "sort.log", env)
            sam.unlink()
            unsorted.unlink()
        commands.run(["sambamba", "index", "-t", str(threads), str(bam)], folder / "bam-index.log", env)
    checkpoint(folder, "alignment", alignment, align, [bam, Path(str(bam) + ".bai")])
    coverage = root / "Summary/SeperateRes/Coverage" / (sample + "_coverage.tsv")
    coverage.parent.mkdir(parents=True, exist_ok=True)
    reference = folder / "Reference"
    reference.mkdir(exist_ok=True)
    link_input(root / "Summary/vOTU/vOTU.fasta", reference / "vOTU.fasta")
    filters = {"min_align": config.get("checkm_min_align", .98), "max_edit_dist": config.get("checkm_max_edit_dist", .02),
               "min_qc": config.get("checkm_min_qc", 20)}
    if not 0 <= filters["min_align"] <= 1 or not 0 <= filters["max_edit_dist"] <= 1 or filters["min_qc"] < 0:
        raise ValueError("Invalid CheckM coverage filters")
    signature = {"alignment": alignment, "checkm": binary_stamp("checkm"), "filters": filters, "proper_pairs_only": True}
    def action():
        commands.run(["checkm", "coverage", "-x", "fasta", "-a", str(filters["min_align"]), "-e", str(filters["max_edit_dist"]),
                      "-m", str(filters["min_qc"]), "-t", str(threads), "--quiet", str(reference), str(coverage), str(bam)],
                     folder / "coverage.log", cpu_env(threads))
    return checkpoint(folder, "coverage", signature, action, [coverage])


def merge_abundance(root, catalog, samples):
    import pandas as pd
    from .TPM_caculate import _extract_tpm_series
    paths = [root / "Summary/SeperateRes/Coverage" / (sample + "_coverage.tsv") for sample in samples]
    target = root / "Summary/vOTU/vOTU.Abundance.csv"
    ids = [record.id for record in SeqIO.parse(root / "Summary/vOTU/vOTU.fasta", "fasta")]
    signature = {"catalog_id": catalog["catalog_id"], "coverage": [file_digest(path) for path in paths] if ids else [],
                 "samples": samples, "tpm_code": file_digest(Path(__file__).with_name("TPM_caculate.py"))}
    def action():
        columns = []
        for sample, path in zip(samples, paths):
            if ids:
                frame = pd.read_csv(path, sep="\t", index_col=0)
                series = _extract_tpm_series(frame, str(path))
                if set(series.index) != set(ids):
                    raise ValueError("CheckM coverage does not cover the exact final vOTU catalog: " + sample)
                series = series.reindex(ids)
            else:
                series = pd.Series([], index=pd.Index([], name="OTU"), dtype=float)
            series.name = sample
            columns.append(series)
        result = pd.concat(columns, axis=1).reindex(ids)
        result.index.name = "OTU"
        result.to_csv(target, float_format="%.10f")
        return {"samples": len(samples), "votus": len(ids), "method": "strict CheckM mapped reads / length; TPM"}
    return checkpoint(root / "Downstream/Abundance", "abundance", signature, action, [target])


def cpu_tasks(root, database, raw, config_path, threads, commands):
    root = Path(root).resolve()
    catalog = load_catalog(root)
    config, paths, _ = preflight(config_path, database, ("checkv", "genomad"))
    samples = catalog["samples"]
    for sample in samples:
        find_reads(raw, sample)
    tasks = [Task("final-quality", lambda cpus: final_quality(root, catalog, config, paths, cpus, commands), cpus=threads),
             Task("final-taxonomy", lambda cpus: final_taxonomy(root, catalog, config, paths, cpus, commands), cpus=threads)]
    if catalog["genes"]["contigs"]:
        tasks.append(Task("bwa-index", lambda cpus: bwa_index(root, catalog, cpus, commands), cpus=threads))
        for sample in samples:
            tasks.append(Task(sample + ":coverage", lambda cpus, sample=sample: sample_coverage(root, catalog, raw, sample, config, cpus, commands),
                              ("bwa-index",), cpus=threads))
    tasks.append(Task("abundance", lambda cpus: merge_abundance(root, catalog, samples),
                      tuple(sample + ":coverage" for sample in samples) if catalog["genes"]["contigs"] else (), cpus=1))
    return catalog, tasks


def finish_cpu(root, catalog, records):
    root = Path(root)
    outputs = [root / "Summary/vOTU" / name for name in ("vOTU.fasta", "vOTU_members.tsv", "vOTU.Abundance.csv", "vOTU.Taxonomy.csv", "vOTU_CheckRes/quality_summary.tsv")]
    value = {"schema": "viotucluster-downstream-cpu-v1", "status": "completed", "catalog_id": catalog["catalog_id"],
             "outputs": {str(path.relative_to(root)): file_digest(path) for path in outputs}, "tasks": records}
    write_json(root / "Downstream/cpu.json", value)
    return value


def main(argv=None):
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("action", choices=("annotate",))
    parser.add_argument("--genes", type=Path, required=True)
    parser.add_argument("--fasta", type=Path, required=True)
    parser.add_argument("--output", type=Path, required=True)
    parser.add_argument("--database", type=Path, required=True)
    parser.add_argument("--threads", type=int, default=1)
    args = parser.parse_args(argv)
    from .native_inputs import annotate_genomad
    annotate_genomad(args.genes, args.fasta, args.output, args.database, args.threads)


if __name__ == "__main__":
    main()
