import csv
import json
import subprocess
import sys
from pathlib import Path

import pandas as pd
import pytest
from Bio import SeqIO

from ViOTUcluster.CrossValid import select_contigs
from ViOTUcluster.check_removal import filter_sequences
from ViOTUcluster.hallmark import read_hallmark_counts, run_hallmark
from test_capsid import config_fixture, Screen


def caller_fixture(root):
    names = ["baseline", "rescued", "ordinary", "plasmid", "chromosome", "vs_only", "vv_base"]
    gn, vv, vs, output = [root / name for name in ["gn", "vv", "vs", "output"]]
    for path in [gn, vv, vs, output]:
        path.mkdir()
    pd.DataFrame({"seq_name": names, "virus_score": [.95, .2, .2, .2, .2, .2, .2],
                  "n_hallmarks": [1, 0, 0, 0, 0, 0, 0], "fdr": [.01, .8, .8, .8, .8, .8, .8]}).to_csv(
                      gn / "sample_virus_summary.tsv", sep="\t", index=False)
    pd.DataFrame({"seq_name": ["plasmid"]}).to_csv(gn / "sample_plasmid_summary.tsv", sep="\t", index=False)
    pd.DataFrame({"Contig": names, "Prediction": ["Uncertain", "Uncertain", "Uncertain", "Plasmid", "Chromosome", "Uncertain", "Virus"]}).to_csv(
        vv / "sample_result_table.csv", index=False)
    pd.DataFrame({"seq_name": names, "max_score": [.1, .1, .1, .1, .1, .98, .1],
                  "hallmark": [0, 0, 0, 0, 0, 1, 0], "max_score_group": ["dsDNAphage"] * 7}).to_csv(
                      vs / "final-viral-score.tsv", sep="\t", index=False)
    table = root / "hallmarks.tsv"
    pd.DataFrame({"contig_id": names, "capsid_count": [0, 1, 0, 1, 1, 0, 0]}).to_csv(table, sep="\t", index=False)
    return gn, vv, vs, output, table


@pytest.mark.parametrize("mode", ["concentration", "non-concentration"])
def test_capsid_hallmark_changes_candidate_selection_and_preserves_original_vetoes(tmp_path, mode):
    gn, vv, vs, output, table = caller_fixture(tmp_path)
    baseline = select_contigs(gn, vv, vs, "sample", output, mode)
    expected = {"baseline", "vv_base", "vs_only"}
    assert baseline == expected
    augmented = select_contigs(gn, vv, vs, "sample", output, mode, table)
    expected |= {"rescued", "chromosome"} if mode == "concentration" else {"rescued"}
    assert augmented == expected
    assert "ordinary" not in augmented and "plasmid" not in augmented
    report = pd.read_csv(output / "sample_viral_evidence.tsv", sep="\t").set_index("contig_id")
    assert report.loc["rescued", "baseline_selected"] == 0
    assert report.loc["rescued", "selected"] == 1
    assert report.loc["rescued", "decision"] == "added_capsid_hallmark"
    assert report.loc["baseline", "capsid_count"] == 0 and report.loc["baseline", "selected"] == 1
    assert report.loc["plasmid", "decision"] == "excluded_plasmid"


def test_checkv_hmm_miss_does_not_erase_capsid_hallmark(tmp_path):
    fasta = tmp_path / "selected.fasta"
    sequence = ">baseline\nATGC\n>rescued\nATGC\n>ordinary\nATGC\n"
    fasta.write_text(sequence)
    quality = tmp_path / "quality.tsv"
    pd.DataFrame({"contig_id": ["baseline", "rescued", "ordinary"],
                  "viral_genes": [1, 0, 0], "host_genes": [1, 1, 1], "provirus": ["No"] * 3}).to_csv(quality, sep="\t", index=False)
    table = tmp_path / "hallmarks.tsv"
    table.write_text("contig_id\tcapsid_count\nbaseline\t0\nrescued\t1\nordinary\t0\n")
    filter_sequences(quality, str(fasta))
    assert {record.id for record in SeqIO.parse(fasta, "fasta")} == {"baseline"}
    fasta.write_text(sequence)
    filter_sequences(quality, str(fasta), table)
    assert {record.id for record in SeqIO.parse(fasta, "fasta")} == {"baseline", "rescued"}
    report = pd.read_csv(tmp_path / "selected_checkv_evidence.tsv", sep="\t").set_index("contig_id")
    assert report.loc["rescued", "viral_genes"] == 0
    assert report.loc["rescued", "esmcapsid_capsid_genes"] == 1
    assert not report.loc["rescued", "removed"]


def test_genomad_provirus_is_mapped_to_its_original_contig_before_fusion(tmp_path):
    gn, vv, vs, output, table = caller_fixture(tmp_path)
    path = gn / "sample_virus_summary.tsv"
    frame = pd.read_csv(path, sep="\t")
    frame.loc[0, "seq_name"] = "baseline|provirus_10_2000"
    frame.to_csv(path, sep="\t", index=False)
    known = set(pd.read_csv(table, sep="\t")["contig_id"])
    result = select_contigs(gn, vv, vs, "sample", output, "non-concentration", table, contig_ids=known)
    assert "baseline" in result and "baseline|provirus_10_2000" not in result


def test_hallmark_runs_on_unselected_contigs_and_keeps_samples_separate(tmp_path, monkeypatch):
    config = config_fixture(tmp_path)
    spec = json.loads(config.read_text())
    del spec["c_model"], spec["c_adapter"]
    config.write_text(json.dumps(spec))
    source = tmp_path / "input"
    source.mkdir()
    for name in ["one", "two"]:
        (source / f"{name}.fasta").write_text(">same_contig\nATGAAA\n")
    def predict(fasta, output, config):
        proteins = output / "proteins.faa"
        seq = "MAG" if fasta.stem == "one" else "AAA"
        proteins.write_text(f">same_contig_1 # 1 # 9 # 1 # ID=1_1;partial=00;\n{seq}\n")
        return proteins, {"1_1": {"votu_id": "same_contig", "gene_start": 1, "gene_end": 9, "gene_strand": "+", "partial": "00"}}
    monkeypatch.setattr("ViOTUcluster.capsid._predict_genes", predict)
    out = tmp_path / "result"
    summary = run_hallmark(config, source, out, screen_factory=Screen)
    assert summary["status"] == "completed"
    base = out / "SeprateFile"
    assert read_hallmark_counts(base / "one/RoughViralPrediction/esmcapsid/contig_hallmarks.tsv") == {"same_contig": 1}
    assert read_hallmark_counts(base / "two/RoughViralPrediction/esmcapsid/contig_hallmarks.tsv") == {"same_contig": 0}
    assert not (out / "Summary/vOTU").exists()


def test_no_orfs_is_a_successful_zero_hallmark_result(tmp_path, monkeypatch):
    config = config_fixture(tmp_path)
    source = tmp_path / "input"
    source.mkdir()
    (source / "sample.fasta").write_text(">empty_contig\nATGC\n")
    def predict(fasta, output, config):
        proteins = output / "proteins.faa"
        proteins.touch()
        return proteins, {}
    monkeypatch.setattr("ViOTUcluster.capsid._predict_genes", predict)
    def unexpected(config):
        pytest.fail("S should not be loaded when no ORFs exist")
    result = run_hallmark(config, source, tmp_path / "output", screen_factory=unexpected)
    assert result["samples"][0]["capsid_contigs"] == 0


def test_empty_new_selection_replaces_stale_filtered_fasta(tmp_path):
    source = tmp_path / "contigs.fasta"
    source.write_text(">old\nATGC\n")
    (tmp_path / "sample_filtered.fasta").write_text(source.read_text())
    (tmp_path / "sample_viral_predictionsList.csv").write_text("Sequence Id\n")
    subprocess.run([sys.executable, "-m", "ViOTUcluster.FilterRawResSeqs", str(source), "sample", str(tmp_path)], check=True)
    assert (tmp_path / "sample_filtered.fasta").read_text() == ""


def test_upstream_hallmark_failure_stops_before_cross_validation(tmp_path, monkeypatch):
    from ViOTUcluster.pipeline import ViOTUclusterPipeline
    monkeypatch.setattr(ViOTUclusterPipeline, "_find_script_dir", lambda self: str(tmp_path))
    pipeline = ViOTUclusterPipeline(str(tmp_path), str(tmp_path), str(tmp_path), str(tmp_path),
                                    hallmark_config=str(tmp_path / "config.json"))
    for name in ["validate_inputs", "setup_directories", "run_filter_contigs"]:
        monkeypatch.setattr(pipeline, name, lambda: True)
    calls = []
    monkeypatch.setattr(pipeline, "_run_module", lambda name, *args: calls.append(name) or True)
    def fail(*args, **kwargs):
        raise RuntimeError("S inference failed")
    monkeypatch.setattr("ViOTUcluster.discovery.launch_discovery", fail)
    assert pipeline.run() == 1
    assert calls == []


def test_shared_scores_resume_and_threshold_changes_do_not_reload_the_encoder(tmp_path):
    from ViOTUcluster.shared_hmm import file_digest
    config = config_fixture(tmp_path)
    release_path = tmp_path / "s/heads/two_stage_layer16_hardneg/two_stage_config.json"
    release = json.loads(release_path.read_text())
    release["normal_head"]["positive_threshold"] = .99
    release["hardneg_head"]["positive_threshold"] = .9675
    release_path.write_text(json.dumps(release))
    source = tmp_path / "input"
    source.mkdir()
    fasta = source / "sample.fasta"
    fasta.write_text(">contig_with_underscores\nATGAAAGGG\n")
    bundle = tmp_path / "shared/sample"
    bundle.mkdir(parents=True)
    (bundle / "proteins.faa").write_text(">contig_with_underscores_1 # 1 # 9 # 1 # ID=1_1;partial=00;\nMAG\n")
    (bundle / "genes.tsv").write_text("protein_id\tcontig_id\tstart\tend\tstrand\tpartial\n"
        "contig_with_underscores_1\tcontig_with_underscores\t1\t9\t1\t00\n")
    (bundle / "genes.json").write_text(json.dumps({"status": "completed", "input_sha256": file_digest(fasta)}))
    output = tmp_path / "result"
    first = run_hallmark(config, source, output, screen_factory=Screen, shared_genes=bundle.parent)
    assert first["new_proteins_inferred"] == 1 and first["samples"][0]["capsid_contigs"] == 1
    def no_encoder(config):
        pytest.fail("Saved scores must be reused without loading the encoder")
    second = run_hallmark(config, source, output, screen_factory=no_encoder, shared_genes=bundle.parent)
    assert second["cache_reused"] and second["new_proteins_inferred"] == 0
    release["normal_head"]["positive_threshold"] = 1.0
    release_path.write_text(json.dumps(release))
    third = run_hallmark(config, source, output, screen_factory=no_encoder, shared_genes=bundle.parent)
    assert third["new_proteins_inferred"] == 0 and third["samples"][0]["capsid_contigs"] == 0
