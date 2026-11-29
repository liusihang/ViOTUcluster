"""Callable VirSorter2 discovery, including regions; no workflow engine.

The fixed GPL-2.0 scientific kernels are attributed under _vendor/virsorter.
One isolated CPU worker owns this module, its model cache and stdout captures.
"""
from contextlib import redirect_stdout
import importlib
import json
from pathlib import Path
import shutil
import time

from .shared_genes import validate_bundle, virsorter_view
from .shared_io import write_json


def _kernel(name, *args, stdout=None, **kwargs):
    module = importlib.import_module("ViOTUcluster._vendor.virsorter." + name)
    arguments = [str(value) for value in args]
    try:
        if stdout is None:
            return module.main([name] + arguments, **kwargs)
        with Path(stdout).open("w") as handle, redirect_stdout(handle):
            return module.main([name] + arguments, **kwargs)
    except SystemExit as exc:
        if exc.code not in (None, 0):
            raise RuntimeError("VirSorter2 kernel failed: {} ({})".format(name, exc.code)) from exc


def _join(output, inputs, header=False):
    with Path(output).open("wb") as target:
        for index, path in enumerate(inputs):
            with Path(path).open("rb") as source:
                if header and index:
                    next(source, None)
                shutil.copyfileobj(source, target)


def run_virsorter(bundle, tax, fasta, output, database, groups, threads=1, min_score=.5):
    from ._vendor.virsorter import config, extract_feature_from_gff, add_unaligned_to_hmm_featrues
    from ._vendor.virsorter import provirus, classify_trimed, extract_provirus_seqs, filter_score_table
    from ._vendor.virsorter.models import load_model

    started = time.monotonic()
    bundle, output, database, tax, fasta = map(Path, (bundle, output, database, tax, fasta))
    validate_bundle(bundle, fasta)
    groups = [value.strip() for value in groups.split(",")] if isinstance(groups, str) else list(groups)
    if not groups or len(groups) != len(set(groups)):
        raise ValueError("VirSorter2 groups must be nonempty and unique")
    for group in groups:
        if not (database / "group" / group / "model").is_file():
            raise ValueError("Missing VirSorter2 group model: " + group)
    output.mkdir(parents=True, exist_ok=True)
    work = output / "features"
    work.mkdir(exist_ok=True)
    view = bundle / "virsorter"
    if not (view / "genes.gff").is_file():
        virsorter_view(bundle, view)
    gff, faa, fna = [view / name for name in ("genes.gff", "proteins.faa", "contigs.fna")]
    rbs = database / "rbs/rbs-catetory.tsv"
    common_features = work / "common.gff.tsv"
    extract_feature_from_gff.main(str(gff), str(rbs), str(common_features))
    group_info = []
    for group in groups:
        folder = work / group
        folder.mkdir(exist_ok=True)
        hallmark = database / "group" / group / "hallmark-gene.list"
        hallmark = str(hallmark) if hallmark.is_file() else None
        hmm_features, features, scores = [folder / name for name in ("hmm.tsv", "features.tsv", "scores.tsv")]
        with hmm_features.open("w") as handle, redirect_stdout(handle):
            add_unaligned_to_hmm_featrues.main(str(faa), str(tax), hallmark)
        _kernel("merge_hmm_gff_features", common_features, hmm_features, stdout=features)
        model = database / "group" / group / "model"
        _kernel("classify", features, model, group, scores)
        group_info.append({"name": group, "folder": folder, "features": features,
                           "scores": scores, "hallmark": hallmark, "model": str(model)})
    full_scores = work / "full-scores.tsv"
    _kernel("merge_clf_from_groups", full_scores, *(item["scores"] for item in group_info))
    raw_full, full, hallmark_counts, raw_short, short = [work / name for name in
        ("full.raw.fna", "full.fna", "hallmark-counts.tsv", "short.raw.fna", "short.fna")]
    _kernel("pick_viral_contig_from_clf", min_score, full_scores, fna, stdout=raw_full)
    group_string = ",".join(groups)
    _kernel("add_extra_to_fullseq_fasta_header", raw_full,
            ",".join(str(item["features"]) for item in group_info), group_string, stdout=full)
    with_hallmark = [item for item in group_info if item["hallmark"]]
    if with_hallmark:
        _kernel("get_hallmark_cnt_for_each_seq", hallmark_counts,
                ",".join(item["name"] for item in with_hallmark),
                ",".join(item["hallmark"] for item in with_hallmark),
                ",".join(str(tax) for _ in with_hallmark))
    else:
        hallmark_counts.write_text("seqname\n")
    _kernel("get_seq_w_lt2gene_w_hallmark", hallmark_counts, full_scores, fna, stdout=raw_short)
    _kernel("add_extra_to_lt2gene_fasta_header", raw_short,
            ",".join(str(gff) for _ in groups), ",".join(str(tax) for _ in groups), group_string, stdout=short)

    # All contigs are handled in one worker. This removes per-split model loads
    # while preserving the original per-contig boundary algorithm and order.
    for item in group_info:
        item["boundary"] = item["folder"] / "boundary.tsv"
        provirus.main(str(gff), str(tax), str(rbs), item["model"], str(item["boundary"]),
                      str(item["folder"] / "region-features.tsv"), item["hallmark"],
                      str(full_scores), item["name"], min_score)
    part_table, full_table = work / "part.raw.tsv", work / "full.raw.tsv"
    _kernel("merge_provirus_from_groups", ",".join(str(item["boundary"]) for item in group_info),
            group_string, part_table, full_table)
    full_trim, part, full_boundary, part_boundary = [work / name for name in
        ("full.trim.fna", "part.fna", "full-boundary.tsv", "part-boundary.tsv")]
    extract_provirus_seqs.main(str(fna), str(full_table), str(part_table), str(full_trim),
                              str(part), str(full_boundary), str(part_boundary), False)
    short_suffix = work / "short.suffix.fna"
    _kernel("add_suffix_seqname_keep_desc", short, "||lt2gene", stdout=short_suffix)
    combined = work / "combined.fna"
    _join(combined, (full_trim, part, short_suffix))
    trimmed_scores = []
    for item in group_info:
        scores = item["folder"] / "region-scores.tsv"
        classify_trimed.main(str(gff), str(tax), str(rbs), item["model"], str(combined),
                             str(scores), item["hallmark"], item["name"])
        trimmed_scores.append(scores)
    merged = work / "region-scores.tsv"
    _kernel("merge_clf_trim_from_groups", merged, *trimmed_scores)
    enriched = work / "scores-extra.tsv"
    _kernel("add_extra_to_table", merged, combined, enriched)
    options = config.get_default_config()
    options.update(PROBA_CUTOFF=min_score, MIN_LENGTH=300, GROUPS=groups,
                   KEEP_ORIGINAL_SEQ=True, HALLMARK_REQUIRED=False,
                   HALLMARK_REQUIRED_ON_SHORT=False, VIRAL_GENE_REQUIRED=False,
                   HIGH_CONFIDENCE_ONLY=False, EXCLUDE_LT2GENE=False,
                   VIRAL_GENE_ENRICH_OFF=False)
    config_path = output / "config.json"
    write_json(config_path, options)
    score_file = output / "final-viral-score.tsv"
    selected_trim = work / "selected.trim.fna"
    filter_score_table.main(str(config_path), str(enriched), str(combined), str(score_file),
                            str(selected_trim), False, False, False)
    _kernel("keep_original_seq", selected_trim, fasta, stdout=output / "final-viral-combined.fa")
    all_boundary = work / "boundary.all.tsv"
    _join(all_boundary, (full_boundary, part_boundary), header=True)
    _kernel("finalize_boundary_file", all_boundary, score_file, stdout=output / "final-viral-boundary.tsv")
    info = {"tool": "VirSorter2 callable kernels", "genes": str(bundle.resolve()),
            "hmm_search": str(tax.resolve()), "gene_prediction_calls": 0, "hmm_search_calls": 0,
            "snakemake_calls": 0, "groups": groups, "model_loads": load_model.cache_info().misses,
            "elapsed_seconds": round(time.monotonic() - started, 3)}
    write_json(output / "shared_input.json", info)
    return info
