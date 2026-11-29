import csv
import json
from pathlib import Path
import shutil

import numpy as np
import pytest

from ViOTUcluster.shared_io import file_digest, write_json
from ViOTUcluster.screen_exchange import identity
from ViOTUcluster.downstream_state import bind_files, write_table
from ViOTUcluster.capsid_exchange import (INPUT_FILES, SCORE_FIELDS, load_capsid_input, run_capsid_input,
                                        export_capsid_results, import_capsid_results)


def c_input(root, empty=False):
    root.mkdir()
    proteins = [("vOTU1_1", "vOTU1", "MAG"), ("vOTU2_1", "vOTU2", "MAG"), ("vOTU2_2", "vOTU2", "AAA")] if not empty else []
    (root / "proteins.faa").write_text("".join(">{}\n{}\n".format(name, seq) for name, _, seq in proteins))
    genes, scores = [], []
    for index, (name, votu, sequence) in enumerate(proteins, 1):
        genes.append(dict(protein_id=name, contig_id=votu, gene_index=index, start=1, end=9, strand=1, partial="00"))
        scores.append(dict(protein_id=name, contig_id=votu, gene_start=1, gene_end=9, gene_strand=1, partial="00", aa_length=3,
                           input_status="valid", normal_score=.999 if sequence.startswith("M") else .1,
                           hardneg_score=.998 if sequence.startswith("M") else .2, capsid_pred=int(sequence.startswith("M")), processed_aa=3, truncated=0))
    write_table(root / "genes.tsv", genes, ["protein_id", "contig_id", "gene_index", "start", "end", "strand", "partial"])
    write_table(root / "contigs.tsv", [{"contig_id": name, "length_bp": 20} for name in ("vOTU1", "vOTU2")], ["contig_id", "length_bp"])
    write_table(root / "prior_scores.tsv", scores, SCORE_FIELDS)
    refresh_input(root, len(proteins))
    return root


def refresh_input(root, count=None):
    old = json.loads((root / "capsid-input.json").read_text()) if (root / "capsid-input.json").exists() else {}
    count = old.get("protein_count", 0) if count is None else count
    value = {"schema": "viotucluster-capsid-input-v1", "catalog_id": "catalog-control", "s_model_identity": "frozen-s",
             "protein_count": count, "scored_proteins": count, "missing_score_proteins": 0,
             "files": bind_files(root, INPUT_FILES)}
    value["input_id"] = identity(value)
    write_json(root / "capsid-input.json", value)


def test_portable_c_reuses_all_s_and_exact_c_sequences_then_replays_without_models(tmp_path):
    pytest.importorskip("esmcapsid")
    from test_capsid import config_fixture, Encoder
    assets = tmp_path / "assets"
    assets.mkdir()
    config = config_fixture(assets)
    value = json.loads(config.read_text())
    del value["s_model"]
    config.write_text(json.dumps(value))
    inputs = c_input(tmp_path / "input")
    moved = tmp_path / "moved"
    shutil.copytree(inputs, moved)
    shutil.rmtree(inputs)
    calls = []
    class CountingEncoder(Encoder):
        def encode(self, records):
            calls.extend(record.sequence for record in records)
            return super().encode(records)
    output = tmp_path / "gpu"
    first = run_capsid_input(config, moved, output, encoder_factory=CountingEncoder)
    assert calls == ["MAG"]
    assert first["new_c_proteins_inferred"] == 1
    assert first["new_s_proteins_inferred"] == 0 and first["upstream_s_proteins_reused"] == 3
    assert first["candidate_count"] == 2
    class ForbiddenEncoder:
        def __init__(self, config):
            raise AssertionError("Cached replay must not load C")
    replay = run_capsid_input(config, moved, output, encoder_factory=ForbiddenEncoder)
    assert replay["new_c_proteins_inferred"] == 0
    exported = tmp_path / "return"
    export_capsid_results(output, exported)
    assert not (exported / "Cache").exists()
    assert len(list(exported.iterdir())) == 10
    destination = tmp_path / "final"
    import_capsid_results(moved, exported, destination)
    assert np.load(destination / "c_embeddings.npy").shape == (2, 1280)


def test_c_input_rejects_changed_files_and_coordinates_even_after_rebinding(tmp_path):
    inputs = c_input(tmp_path / "input")
    path = inputs / "prior_scores.tsv"
    path.write_text(path.read_text().replace("vOTU1\t1\t9", "vOTU1\t2\t9"))
    with pytest.raises(ValueError, match="Changed or missing"):
        load_capsid_input(inputs)
    refresh_input(inputs)
    with pytest.raises(ValueError, match="mapping differs"):
        load_capsid_input(inputs)


def test_return_from_another_catalog_is_rejected_before_installing_outputs(tmp_path):
    inputs = c_input(tmp_path / "input")
    result = tmp_path / "result"
    result.mkdir()
    write_json(result / "capsid-results.json", {"schema": "viotucluster-capsid-results-v1", "status": "completed", "input_id": "wrong"})
    with pytest.raises(ValueError, match="different final"):
        import_capsid_results(inputs, result, tmp_path / "final")
    assert not (tmp_path / "final").exists()


def test_zero_orfs_keeps_every_votu_without_loading_s_or_c(tmp_path):
    pytest.importorskip("esmcapsid")
    from test_capsid import config_fixture
    assets = tmp_path / "assets"
    assets.mkdir()
    config = config_fixture(assets)
    value = json.loads(config.read_text())
    del value["s_model"]
    config.write_text(json.dumps(value))
    inputs = c_input(tmp_path / "input", empty=True)
    class ForbiddenEncoder:
        def __init__(self, config):
            raise AssertionError("No positive proteins")
    result = run_capsid_input(config, inputs, tmp_path / "gpu", encoder_factory=ForbiddenEncoder)
    assert result["candidate_count"] == 0
    import_capsid_results(inputs, tmp_path / "gpu", tmp_path / "final")
    assert len(list(csv.DictReader((tmp_path / "final/votu_capsid_summary.tsv").open(), delimiter="\t"))) == 2


def test_read_matching_rejects_ambiguous_mates(tmp_path):
    from ViOTUcluster.downstream_catalog import find_reads
    for name in ("sample_R1.fastq", "sample_R1_again.fastq", "sample_R2.fq.gz"):
        (tmp_path / name).write_text("")
    with pytest.raises(ValueError, match="exactly one R1"):
        find_reads(tmp_path, "sample")


def test_capsid_stage_does_not_import_cpu_tools(tmp_path, monkeypatch):
    from ViOTUcluster import downstream
    import ViOTUcluster.capsid_exchange as module
    monkeypatch.setattr(module, "run_capsid_input", lambda *a, **k: {"status": "completed"})
    assert downstream.main(["--stage", "capsid", "--capsid-input", str(tmp_path), "--capsid-config", str(tmp_path / "gpu.json"), "--output", str(tmp_path / "gpu")]) == 0


def test_partial_s_evidence_only_infers_missing_protein_when_model_identity_matches(tmp_path):
    pytest.importorskip("esmcapsid")
    import hashlib
    from test_capsid import config_fixture, Screen, Encoder
    from ViOTUcluster.capsid import load_config
    from ViOTUcluster.hallmark import _shared_screen_signature
    assets = tmp_path / "assets"
    assets.mkdir()
    config = config_fixture(assets)
    inputs = c_input(tmp_path / "input")
    spec = load_config(config)
    _, namespace = _shared_screen_signature(spec, [], None, input_identity=[])
    release = json.loads((assets / "s/heads/two_stage_layer16_hardneg/two_stage_config.json").read_text())
    model_id = hashlib.sha256(json.dumps({"score": namespace, "release": release}, sort_keys=True).encode()).hexdigest()
    rows = list(csv.DictReader((inputs / "prior_scores.tsv").open(), delimiter="\t"))
    for name in ("normal_score", "hardneg_score", "capsid_pred", "processed_aa", "truncated"):
        rows[-1][name] = ""
    write_table(inputs / "prior_scores.tsv", rows, SCORE_FIELDS)
    manifest = json.loads((inputs / "capsid-input.json").read_text())
    manifest.update(s_model_identity=model_id, scored_proteins=2, missing_score_proteins=1, files=bind_files(inputs, INPUT_FILES))
    manifest.pop("input_id")
    manifest["input_id"] = identity(manifest)
    write_json(inputs / "capsid-input.json", manifest)
    seen = []
    class CountingScreen(Screen):
        def predict(self, records):
            seen.extend(record.sequence for record in records)
            return super().predict(records)
    result = run_capsid_input(config, inputs, tmp_path / "gpu", screen_factory=CountingScreen, encoder_factory=Encoder)
    assert seen == ["AAA"]
    assert result["new_s_proteins_inferred"] == 1 and result["upstream_s_proteins_reused"] == 2
    assert result["new_c_proteins_inferred"] == 1 and result["candidate_count"] == 2


def test_checkv_reuse_requires_the_complete_original_search_context(tmp_path, monkeypatch):
    from ViOTUcluster import downstream_cpu as module
    from ViOTUcluster.discovery_executor import Commands
    root = tmp_path
    (root / "Summary/vOTU").mkdir(parents=True)
    (root / "Downstream/Genes").mkdir(parents=True)
    (root / "Downstream/Genes/proteins.faa").write_text(">vOTU1_1\nMAG\n")
    fasta = root / "Summary/vOTU/vOTU.fasta"
    fasta.write_text(">vOTU1\nATGGCTGGT\n")
    source = root / "Discovery/sample/checkv"
    source.mkdir(parents=True)
    candidates = source.parent / "candidates.fasta"
    candidates.write_text(">original\nATGGCTGGT\n")
    quality = source / "quality_summary.tsv"
    quality.write_text("contig_id\tcheckv_quality\noriginal\tLow-quality\n")
    receipt = {("sample", "checkv"): {"outputs": {"quality_summary.tsv": file_digest(quality)}}}
    monkeypatch.setattr(module, "_source_contexts", lambda *a: ({"vOTU1": ("sample", "original")}, receipt))
    config = {"_native_signatures": {"checkv": "frozen"}}
    catalog = {"catalog_id": "first"}
    first = module.final_quality(root, catalog, config, {"checkv": tmp_path}, 1, Commands())
    assert first["detail"]["reused_genomes"] == 1
    candidates.write_text(candidates.read_text() + ">another\nATGCCCCCC\n")
    calls = []
    def native(tool, genes, destination, *args, **kwargs):
        calls.append(tool)
        destination.mkdir(parents=True, exist_ok=True)
        (destination / "quality_summary.tsv").write_text("contig_id\tcheckv_quality\nvOTU1\tLow-quality\n")
    monkeypatch.setattr(module, "_native_step", native)
    second = module.final_quality(root, catalog, config, {"checkv": tmp_path}, 1, Commands())
    assert calls == ["checkv"] and second["detail"]["new_checkv_genomes"] == 1


def test_pipeline_stream_checks_a_failed_producer(tmp_path):
    import os
    import subprocess
    import sys
    from ViOTUcluster.discovery_executor import Commands
    with pytest.raises(subprocess.CalledProcessError):
        Commands().pipeline([[sys.executable, "-c", "raise SystemExit(3)"],
                             [sys.executable, "-c", "import sys; sys.stdin.read()"]], tmp_path / "pipe.log", os.environ.copy())


def test_pipeline_does_not_wait_for_a_producer_after_its_consumer_failed(tmp_path):
    import os,subprocess,sys,time
    from ViOTUcluster.discovery_executor import Commands
    started = time.monotonic()
    with pytest.raises(subprocess.CalledProcessError):
        Commands().pipeline([[sys.executable, "-c", "import time; time.sleep(10)"],
                             [sys.executable, "-c", "raise SystemExit(4)"]], tmp_path / "pipe.log", os.environ.copy())
    assert time.monotonic() - started < 5


def test_single_ready_cpu_task_receives_the_full_available_budget():
    from ViOTUcluster.discovery_executor import Task, execute
    results, _ = execute([Task("one", lambda cpus: cpus, cpus=8)], 8, max_cpu_jobs=2)
    assert results["one"] == 8


def test_known_absence_of_genomad_taxonomy_is_reused_with_legacy_placeholder(tmp_path, monkeypatch):
    from ViOTUcluster import downstream_cpu as module
    root = tmp_path
    bundle = root / "SharedGenes/sample"
    bundle.mkdir(parents=True)
    (bundle / "proteins.faa").write_text(">source_1\nMAG\n")
    (bundle / "genes.tsv").write_text("verified public genes")
    annotation = root / "Discovery/sample/genomad/sample_annotate"
    annotation.mkdir(parents=True)
    write_json(annotation / "shared_gene_input.json", {"status": "completed", "signature": {"sensitivity": 4.2,
               "conservative_taxonomy": False, "proteins": file_digest(bundle / "proteins.faa"), "genes": file_digest(bundle / "genes.tsv")}})
    (annotation / "sample_taxonomy.tsv").write_text("seq_name\tlineage\n")
    (root / "Summary/vOTU").mkdir(parents=True)
    (root / "Summary/vOTU/vOTU.fasta").write_text(">vOTU1\nATGGCTGGT\n")
    monkeypatch.setattr(module, "_source_contexts", lambda *a: ({"vOTU1": ("sample", "source")}, {("sample", "genomad"): {}}))
    class CommandsForbidden:
        def run(self, *args):
            raise AssertionError("Completed marker absence must not run MMseqs again")
    result = module.final_taxonomy(root, {"catalog_id": "control"}, {"_native_signatures": {"genomad": "frozen"}}, {}, 1, CommandsForbidden())
    assert result["detail"]["reused_genomes"] == 1 and result["detail"]["new_annotated_genomes"] == 0
    rows = list(csv.DictReader((root / "Summary/vOTU/vOTU.Taxonomy.csv").open(), delimiter="\t"))
    assert rows[0]["OTU"] == "vOTU1" and rows[0]["Realm"] == "Unclassified_virus"


def test_genomad_root_and_empty_positional_taxonomy_ranks_do_not_shift():
    from ViOTUcluster.format_taxonomy import parse_lineage
    row = parse_lineage("Viruses;Riboviria;Orthornavirae;Kitrinoviricota;Tolucaviricetes;Tolivirales;Tombusviridae")
    assert row["Realm"] == "Riboviria" and row["Family"] == "Tombusviridae"
    row = parse_lineage("Viruses;Duplodnaviria;Heunggongvirae;Uroviricota;Caudoviricetes;;")
    assert row["Class"] == "Caudoviricetes" and row["Order"] is None and row["Family"] is None
    row = parse_lineage("RealmA;;PhylumA;ClassA;;FamilyA")
    assert row["Kingdom"] is None and row["Phylum"] == "PhylumA" and row["Family"] == "FamilyA"


def test_vrhyme_uses_managed_environment_when_active_shebang_is_stale(tmp_path, monkeypatch):
    import sys
    from ViOTUcluster import downstream_catalog as module
    prefix = tmp_path / "core"
    active = prefix / "bin/vRhyme"
    managed = prefix / "envs/vRhyme/bin/vRhyme"
    for path, header in ((active, "#!/missing/prepacked/python"), (managed, "#!/usr/bin/env python")):
        path.parent.mkdir(parents=True, exist_ok=True)
        path.write_text(header + "\n")
        path.chmod(0o755)
    (managed.parent / "python").symlink_to(sys.executable)
    original = shutil.which
    monkeypatch.setattr(module.shutil, "which", lambda name, **kwargs: str(active) if name == "vRhyme" else original(name, **kwargs))
    assert module._vrhyme_runtime(prefix) == managed


def test_drep_preserves_every_source_bin_in_the_selected_cluster(tmp_path, monkeypatch):
    from ViOTUcluster import downstream_catalog as module
    bins = []
    for index in (1, 2):
        path = tmp_path / ("source{}.fasta".format(index))
        path.write_text(">contig\nATGGCTGGT\n")
        bins.append(path)
    monkeypatch.setattr(module, "binary_stamp", lambda name: [name, 1, 1])
    class NativeDrep:
        def run(self, command, log, env):
            folder = Path(command[2])
            (folder / "dereplicated_genomes").mkdir(parents=True)
            (folder / "data_tables").mkdir()
            shutil.copyfile(bins[1], folder / "dereplicated_genomes/bin000000002.fasta")
            (folder / "data_tables/Cdb.csv").write_text(
                "genome,secondary_cluster\nbin000000001.fasta,1_1\nbin000000002.fasta,1_1\n")
    provenance = [{"source_sample": "sample{}".format(i)} for i in (1, 2)]
    result = module._cluster_bins(tmp_path, bins, provenance, 1, 2, NativeDrep())
    assert len(result) == 1
    assert result[0][1] == [provenance[1], provenance[0]]


@pytest.mark.parametrize("diagnostic,success", [("Error: 0 scaffolds at least 2000 bp were found. Requires at least 2. Exiting.", True),
                                              ("Error: corrupt random forest model", False)])
def test_binning_retains_unbinned_inputs_only_for_the_native_minimum_input_case(tmp_path, diagnostic, success):
    import os
    import subprocess
    import sys
    root = tmp_path / "output"
    sample = root / "SeprateFile/sample"
    (sample / "Binning").mkdir(parents=True)
    (root / "Log").mkdir()
    (sample / "sample_filtered.fasta").write_text(">toy\nATGGCTGGT\n")
    (sample / "Binning/alignment.sorted.bam").touch()
    reads = tmp_path / "reads"
    reads.mkdir()
    for mate in (1, 2):
        (reads / ("sample_R{}.fastq".format(mate))).touch()
    binary = tmp_path / "bin"
    binary.mkdir()
    script = binary / "vRhyme"
    script.write_text("#!" + sys.executable + "\nprint(" + repr(diagnostic) + ")\nraise SystemExit(1)\n")
    script.chmod(0o755)
    env = os.environ.copy()
    env.update(OUTPUT_DIR=str(root), RAW_SEQ_DIR=str(reads), FILES=str(tmp_path / "sample.fasta"), THREADS="1", THREADS_PER_FILE="1",
               VIOTUCLUSTER_PYTHON=sys.executable, REASSEMBLE="false", PATH=str(binary) + os.pathsep + env.get("PATH", ""),
               PYTHONPATH=str(Path(__file__).resolve().parents[1]))
    result = subprocess.run(["bash", str(Path(__file__).resolve().parents[1] / "Modules/binning_merge_module.sh")], env=env,
                            stdout=subprocess.PIPE, stderr=subprocess.STDOUT, text=True)
    assert (result.returncode == 0) == success, result.stdout
    unbinned = root / "Summary/SeperateRes/unbined/sample_unbined.fasta"
    if success:
        assert unbinned.read_text() == ">toy\nATGGCTGGT\n"
    else:
        assert not unbinned.exists()
        assert "corrupt random forest model" in result.stdout
