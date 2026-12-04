import csv
import json
from pathlib import Path
import shutil

import pytest

from ViOTUcluster.shared_io import file_digest, write_json


def test_read_matching_rejects_ambiguous_mates(tmp_path):
    from ViOTUcluster.downstream_catalog import find_reads
    for name in ("sample_R1.fastq", "sample_R1_again.fastq", "sample_R2.fq.gz"):
        (tmp_path / name).write_text("")
    with pytest.raises(ValueError, match="exactly one R1"):
        find_reads(tmp_path, "sample")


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
