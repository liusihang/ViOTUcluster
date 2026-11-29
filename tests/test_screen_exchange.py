import csv
import json
from pathlib import Path
import shutil
from types import SimpleNamespace

import pytest

from ViOTUcluster.screen_exchange import (export_screen_input, load_screen_input, run_screen,
    import_screen_sample, sample_input_id, export_screen_results)
from ViOTUcluster.shared_io import file_digest, write_json
from ViOTUcluster.hallmark import _screen_batches
from test_capsid import config_fixture, Screen


def prepared_fixture(root, samples=("sample.one", "sample_two")):
    root.mkdir()
    (root / "Discovery").mkdir()
    rows = []
    for sample in samples:
        folder = root / "SharedGenes" / sample
        folder.mkdir(parents=True)
        (folder / "proteins.faa").write_text(">same_contig_1\nMAG\n>same_contig_2\nAAA\n")
        (folder / "genes.tsv").write_text("protein_id\tcontig_id\tstart\tend\tstrand\tpartial\n"
            "same_contig_1\tsame_contig\t1\t9\t1\t00\n"
            "same_contig_2\tsame_contig\t10\t18\t-1\t00\n")
        (folder / "contigs.tsv").write_text("contig_id\tlength_bp\nsame_contig\t18\nno_orfs\t6\n")
        rows.append({"sample": sample, "input_sha256": "DNA-" + sample})
    value = {"status": "completed", "samples": rows}
    write_json(root / "Discovery/prepared.json", value)
    manifest = export_screen_input(root)
    value["dataset_id"] = manifest["dataset_id"]
    write_json(root / "Discovery/prepared.json", value)
    return root / "ScreenInput"


def test_protein_package_moves_to_gpu_and_result_moves_back_without_dna_or_native_tools(tmp_path, monkeypatch):
    config = config_fixture(tmp_path)
    source = prepared_fixture(tmp_path / "cpu")
    gpu_input = tmp_path / "gpu/proteins"
    shutil.copytree(source, gpu_input)
    # The GPU has only the three public protein/mapping files per sample.
    assert not list(gpu_input.rglob("*.fna")) and not list(gpu_input.rglob("*.gff"))
    shutil.rmtree(source.parent / "SharedGenes")
    def forbidden(*args, **kwargs):
        pytest.fail("GPU stage attempted gene prediction")
    monkeypatch.setattr("ViOTUcluster.capsid._predict_genes", forbidden)
    gpu_output = tmp_path / "gpu/results"
    result = run_screen(config, gpu_input, gpu_output, screen_factory=Screen)
    assert result["new_proteins_inferred"] == 2  # exact cross-sample AA reuse
    returned = tmp_path / "returned"
    export_screen_results(gpu_output, returned)
    assert not (returned / 'Hallmark/protein_scores.sqlite').exists()
    imported = import_screen_sample(returned, gpu_input, tmp_path / "merge", "sample.one")
    assert imported["status"] == "completed"
    table = tmp_path / "merge/SeprateFile/sample.one/RoughViralPrediction/esmcapsid/contig_hallmarks.tsv"
    with table.open() as handle:
        rows = list(csv.DictReader(handle, delimiter="\t"))
    assert [(row["contig_id"], row["capsid_count"]) for row in rows] == [("same_contig", "1"), ("no_orfs", "0")]


def test_gpu_replay_and_threshold_change_reuse_raw_scores(tmp_path):
    config = config_fixture(tmp_path)
    release_path = tmp_path / "s/heads/two_stage_layer16_hardneg/two_stage_config.json"
    release = json.loads(release_path.read_text())
    for key in release:
        release[key]["positive_threshold"] = .95
    write_json(release_path, release)
    inputs = prepared_fixture(tmp_path / "cpu", ("sample",))
    output = tmp_path / "gpu"
    first = run_screen(config, inputs, output, screen_factory=Screen)
    def forbidden(config):
        pytest.fail("A cached run loaded the model")
    second = run_screen(config, inputs, output, screen_factory=forbidden)
    assert second["cache_reused"] and second["new_proteins_inferred"] == 0
    release["normal_head"]["positive_threshold"] = 1.0
    write_json(release_path, release)
    third = run_screen(config, inputs, output, screen_factory=forbidden)
    assert third["new_proteins_inferred"] == 0 and third["samples"][0]["capsid_contigs"] == 0
    assert first["model_identity"] != third["model_identity"]


def test_modified_protein_package_and_escaping_paths_are_rejected(tmp_path):
    package = prepared_fixture(tmp_path / "cpu", ("sample",))
    (package / "sample/proteins.faa").write_text(">other\nMAG\n")
    with pytest.raises(ValueError, match="checksum"):
        load_screen_input(package)


@pytest.mark.parametrize("alteration", ["wrong_input", "modified_score", "missing_protein", "wrong_count", "wrong_coordinate", "mixed_model"])
def test_invalid_external_evidence_cannot_be_used_as_a_negative_or_a_different_sample(tmp_path, alteration):
    config = config_fixture(tmp_path)
    inputs = prepared_fixture(tmp_path / "cpu", ("sample",))
    output = tmp_path / "gpu"
    run_screen(config, inputs, output, screen_factory=Screen)
    marker = output / "ScreenResults/sample.json"
    receipt = json.loads(marker.read_text())
    if alteration == "wrong_input":
        receipt["input_id"] = "another-input"
    elif alteration == "mixed_model":
        receipt["model_identity"] = "other-model"
    else:
        filename = "contig_hallmarks.tsv" if alteration == "wrong_count" else "protein_scores.tsv"
        path = output / receipt["files"][filename]["path"]
        with path.open() as handle:
            reader = csv.DictReader(handle, delimiter="\t")
            fields, rows = reader.fieldnames, list(reader)
        if alteration == "missing_protein":
            rows.pop()
        elif alteration == "wrong_count":
            rows[0]["capsid_count"] = "99"
        elif alteration == "wrong_coordinate":
            rows[0]["gene_start"] = "2"
        else:
            rows[0]["normal_score"] = "nan"
        with path.open("w") as handle:
            writer = csv.DictWriter(handle, fields, delimiter="\t")
            writer.writeheader()
            writer.writerows(rows)
        if alteration != "modified_score":
            receipt["files"][filename]["sha256"] = file_digest(path)
    write_json(marker, receipt)
    with pytest.raises(ValueError):
        import_screen_sample(output, inputs, tmp_path / "merge", "sample",
                             required_model="expected" if alteration == "mixed_model" else None)
    assert not (tmp_path / "merge/SeprateFile").exists()


def test_length_batches_bound_padding_and_preserve_every_protein_once():
    records = [SimpleNamespace(sequence="M" * length, name=str(length)) for length in (4, 30, 6, 20, 9)]
    config = {"screen_max_tokens": 100, "batch_size": 4, "screen_token_budget": 64}
    batches = list(_screen_batches(records, config))
    assert sorted(record.name for batch in batches for record in batch) == sorted(record.name for record in records)
    assert all((max(len(record.sequence) for record in batch) + 2) * len(batch) <= 64 for batch in batches)


def test_all_empty_proteins_produces_complete_zero_evidence_without_loading_s(tmp_path):
    config = config_fixture(tmp_path)
    inputs = prepared_fixture(tmp_path / "cpu", ("sample",))
    folder = inputs.parent / "SharedGenes/sample"
    (folder / "proteins.faa").write_text("")
    (folder / "genes.tsv").write_text("protein_id\tcontig_id\tstart\tend\tstrand\tpartial\n")
    export_screen_input(inputs.parent)
    def forbidden(config):
        pytest.fail("S loaded for zero proteins")
    output = tmp_path / "gpu"
    result = run_screen(config, inputs, output, screen_factory=forbidden)
    assert result["new_proteins_inferred"] == 0
    assert import_screen_sample(output, inputs, tmp_path / "merge", "sample")["status"] == "completed"
