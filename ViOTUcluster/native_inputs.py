"""Explicit shared-protein entry points for geNomad and CheckV.

The installed scientific modules remain independent dependencies. No package
methods, command lookup, workflow flags or installed sources are replaced.
"""
import argparse
import json
from pathlib import Path
import shutil

from .shared_genes import read_gene_table, validate_bundle, subset_proteins
from .shared_io import file_digest, link_input, write_json


class SharedProteins:
    def __init__(self, bundle):
        self.bundle = Path(bundle)

    def proteins(self):
        for row in read_gene_table(self.bundle):
            yield (row["contig_id"], row["gene_index"], int(row["start"]), int(row["end"]),
                   int(row["strand"]), row["rbs_motif"] or "None", int(row["genetic_code"]), float(row["gc_cont"]))


def annotate_genomad(bundle, fasta, output, database_path, threads, sensitivity=4.2,
                     conservative_taxonomy=False, splits=0, cleanup=False):
    from genomad import database, mmseqs2, taxonomy, utils
    from genomad._paths import GenomadOutputs
    from genomad.modules.annotate import write_genes_output

    bundle, fasta, output, database_path = map(Path, (bundle, fasta, output, database_path))
    validate_bundle(bundle, fasta)
    files = GenomadOutputs(fasta.stem, output)
    files.annotate_dir.mkdir(parents=True, exist_ok=True)
    signature = {"input": file_digest(fasta), "proteins": file_digest(bundle / "proteins.faa"),
                 "genes": file_digest(bundle / "genes.tsv"), "database": str(database_path.resolve()),
                 "sensitivity": sensitivity, "conservative_taxonomy": conservative_taxonomy,
                 "implementation": file_digest(__file__)}
    search_keys = ("input", "proteins", "database", "sensitivity")
    receipt = files.annotate_dir / "shared_gene_input.json"
    expected = [files.annotate_proteins_output, files.annotate_mmseqs2_output,
                files.annotate_genes_output, files.annotate_taxonomy_output, files.annotate_execution_info]
    previous = json.loads(receipt.read_text()) if receipt.is_file() else {}
    if previous and all(path.is_file() for path in expected):
        if previous.get("signature") == signature and previous.get("status") == "completed":
            return previous
    reusable_search = (previous.get("status") == "completed" and files.annotate_mmseqs2_output.is_file()
        and all(previous.get("signature", {}).get(key) == signature[key] for key in search_keys)
        and (not previous.get("mmseqs_sha256") or previous["mmseqs_sha256"] == file_digest(files.annotate_mmseqs2_output)))
    result = {"status": "running", "tool": "geNomad", "signature": signature, "gene_prediction_calls": 0,
              "mmseqs_cache_reused": reusable_search}
    write_json(receipt, result)
    link_input(bundle / "proteins.faa", files.annotate_proteins_output)
    database_obj = database.Database(database_path)
    search = mmseqs2.MMseqs2(files.annotate_mmseqs2_output, files.annotate_mmseqs2_dir,
                           files.annotate_proteins_output, database_obj, use_minimal_db=False)
    if not reusable_search:
        search.run_mmseqs2(threads, sensitivity, .001, splits)
    old_genes = file_digest(files.annotate_genes_output) if files.annotate_genes_output.is_file() else None
    write_genes_output(files.annotate_genes_output, database_obj, SharedProteins(bundle), search)
    taxonomy.write_taxonomic_assignment(files.annotate_taxonomy_output, files.annotate_genes_output,
                                        database_obj, conservative_taxonomy=conservative_taxonomy)
    utils.write_execution_info("annotate", fasta, {"use_minimal_db": False,
                                "sensitivity": sensitivity, "evalue": .001}, files.annotate_execution_info)
    if old_genes and old_genes != file_digest(files.annotate_genes_output):
        for name in ("find_proviruses", "marker_classification", "nn_classification", "aggregated_classification", "score_calibration", "summary"):
            directory = getattr(files, name + "_dir")
            if directory.is_dir():
                shutil.rmtree(directory)
    if cleanup and files.annotate_mmseqs2_dir.is_dir():
        shutil.rmtree(files.annotate_mmseqs2_dir)
    result["status"] = "completed"
    result["mmseqs_sha256"] = file_digest(files.annotate_mmseqs2_output)
    write_json(receipt, result)
    return result


def run_genomad(bundle, argv):
    import genomad
    from genomad.cli import cli
    if genomad.__version__ != "1.8.0":
        raise ValueError("Shared geNomad requires the verified 1.8.0 scientific modules")
    if not argv or argv[0] != "end-to-end":
        raise ValueError("The shared geNomad entry point accepts end-to-end parameters")
    command = cli.commands["end-to-end"]
    # Parsing applies the same presets/defaults as the fixed native command.
    with command.make_context("genomad-shared", list(argv[1:])) as context:
        p = context.params
        annotate_genomad(bundle, p["input"], p["output"], p["database"], p["threads"],
                         p["sensitivity"], p["conservative_taxonomy"], p["splits"], p["cleanup"])
        common = {key: p[key] for key in ("input", "output", "restart", "threads", "verbose")}
        if not p["disable_find_proviruses"]:
            context.invoke(cli.commands["find-proviruses"], **common, database=p["database"],
                           cleanup=p["cleanup"], skip_integrase_identification=p["skip_integrase_identification"],
                           skip_trna_identification=p["skip_trna_identification"])
        context.invoke(cli.commands["marker-classification"], **common, database=p["database"])
        if not p["disable_nn_classification"]:
            context.invoke(cli.commands["nn-classification"], **common, cleanup=p["cleanup"])
            context.invoke(cli.commands["aggregated-classification"], **{key: p[key] for key in
                           ("input", "output", "restart", "verbose")})
        if p["enable_score_calibration"]:
            context.invoke(cli.commands["score-calibration"], **{key: p[key] for key in
                           ("input", "output", "composition", "force_auto", "verbose")})
        names = ("input", "output", "verbose", "min_score", "max_fdr", "min_number_genes",
                 "min_plasmid_marker_enrichment", "min_virus_marker_enrichment", "min_plasmid_hallmarks",
                 "min_plasmid_hallmarks_short_seqs", "min_virus_hallmarks", "min_virus_hallmarks_short_seqs", "max_uscg")
        context.invoke(cli.commands["summary"], **{key: p[key] for key in names})


def run_checkv(bundle, argv):
    import checkv
    from checkv.modules import end_to_end
    if checkv.__version__ != "1.0.3":
        raise ValueError("Shared CheckV requires the verified 1.0.3 scientific modules")
    if not argv or argv[0] != "end_to_end":
        raise ValueError("The shared CheckV entry point accepts end_to_end parameters")
    parser = argparse.ArgumentParser()
    end_to_end.fetch_arguments(parser)
    options = vars(parser.parse_args(argv[1:]))
    output = Path(options["output"])
    temporary = output / "tmp"
    if options["restart"] and temporary.exists():
        shutil.rmtree(temporary)
    options["restart"] = False
    options["tmp"] = str(temporary)
    temporary.mkdir(parents=True, exist_ok=True)
    proteins = temporary / "proteins.faa"
    subset_proteins(bundle, options["input"], proteins)
    (temporary / "proteins").mkdir(exist_ok=True)
    link_input(proteins, temporary / "proteins/1.faa")
    write_json(output / "shared_gene_input.json", {"tool": "CheckV", "genes": str(Path(bundle).resolve()),
               "input_sha256": file_digest(options["input"]), "gene_prediction_calls": 0})
    from .checkv_hmm import search_hmms
    original_search = checkv.utility.search_hmms
    try:
        # Each native caller runs in its own process. Restore the module hook
        # even on failure, so direct Python callers do not inherit the override.
        checkv.utility.search_hmms = search_hmms
        checkv.contamination.main(options)
    finally:
        checkv.utility.search_hmms = original_search
    checkv.completeness.main(options)
    checkv.complete_genomes.main(options)
    checkv.quality_summary.main(options)
    if options["remove_tmp"]:
        shutil.rmtree(temporary)
