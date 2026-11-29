import csv
import json
import sys
from pathlib import Path

import numpy as np
import pytest

from ViOTUcluster.capsid import load_config, run_capsid


def config_fixture(root):
    for name in ("s", "c", "adapter"):
        (root / name).mkdir()
    (root / "s/config.json").write_text("{}")
    (root / "s/model.safetensors").write_bytes(b"fixture")
    (root / "c/config.json").write_text(json.dumps({"model_type": "esm", "hidden_size": 1280, "num_hidden_layers": 33}))
    (root / "c/model.safetensors").write_bytes(b"fixture")
    (root / "adapter/adapter_config.json").write_text("{}")
    (root / "adapter/adapter_model.safetensors").write_bytes(b"fixture")
    heads = root / "s/heads/two_stage_layer16_hardneg"
    release = {}
    for name in ("normal_head", "hardneg_head"):
        folder = heads / name
        folder.mkdir(parents=True)
        for filename in ("export_config.json", "layer16_binary_mlp_head.pt", "feature_mean.npy", "feature_std.npy"):
            (folder / filename).write_bytes(b"fixture")
        release[name] = {"relative_directory": name}
    (heads / "two_stage_config.json").write_text(json.dumps(release))
    config = root / "config.json"
    config.write_text(json.dumps({"s_model": "s", "c_model": "c", "c_adapter": "adapter", "device": "cpu", "batch_size": 1}))
    return config


class Screen:
    def __init__(self, config):
        pass

    def predict(self, records):
        keep = np.array([record.sequence.startswith("M") for record in records])
        return keep * 0.999, keep * 0.998, keep, [len(record.sequence) for record in records]

    def close(self):
        pass


class Encoder:
    def __init__(self, config):
        pass

    def encode(self, records):
        x = np.array([np.full(1280, len(record.sequence), np.float32) for record in records])
        return x, x + 1, [np.ones((len(record.sequence), 1280), np.float32) for record in records]

    def close(self):
        pass


def test_candidate_ids_and_array_rows_do_not_shift_for_invalid_or_negative_inputs(tmp_path):
    config = config_fixture(tmp_path)
    proteins = tmp_path / "proteins.faa"
    proteins.write_text(">duplicate\nMAG\n>duplicate\nAAA\n>invalid\nMA1\n>other\nMAGKT\n")
    out = tmp_path / "out"
    summary = run_capsid(config, out, proteins=proteins, screen_factory=Screen, encoder_factory=Encoder)
    assert summary["candidate_count"] == 2
    rows = list(csv.DictReader((out / "capsid_predictions.tsv").open(), delimiter="\t"))
    assert [row["embedding_row"] for row in rows] == ["0", "", "", "1"]
    assert [row["internal_id"] for row in rows] == [f"seq_{i:09d}" for i in range(1, 5)]
    np.testing.assert_array_equal(np.load(out / "c_embeddings.npy")[:, 0], [3, 5])
    np.testing.assert_array_equal(np.load(out / "c_assembly_embeddings.npy")[:, 0], [4, 6])
    assert json.loads((out / "run.json").read_text())["status"] == "completed"


def test_zero_candidates_produces_esm2_shaped_empty_outputs(tmp_path):
    config = config_fixture(tmp_path)
    proteins = tmp_path / "proteins.faa"
    proteins.write_text(">negative\nAAAA\n")
    out = tmp_path / "out"
    run_capsid(config, out, proteins=proteins, screen_factory=Screen, encoder_factory=Encoder)
    assert np.load(out / "c_embeddings.npy").shape == (0, 1280)
    assert np.load(out / "c_assembly_embeddings.npy").shape == (0, 1280)


def test_old_esmc_model_is_not_silently_used(tmp_path):
    config = config_fixture(tmp_path)
    (tmp_path / "c/config.json").write_text(json.dumps({"model_type": "ESMplusplus", "hidden_size": 1152, "num_hidden_layers": 36}))
    with pytest.raises(ValueError, match="latest ESM2"):
        load_config(config)


def test_failed_inference_has_failed_receipt(tmp_path):
    config = config_fixture(tmp_path)
    proteins = tmp_path / "proteins.faa"
    proteins.write_text(">positive\nMAG\n")
    class Broken(Encoder):
        def encode(self, records):
            raise RuntimeError("out of memory")
    with pytest.raises(RuntimeError, match="out of memory"):
        run_capsid(config, tmp_path / "out", proteins=proteins, screen_factory=Screen, encoder_factory=Broken)
    assert json.loads((tmp_path / "out/run.json").read_text())["status"] == "failed"


def test_gene_coordinates_and_abundance_stay_at_one_row_per_votu(tmp_path, monkeypatch):
    config = config_fixture(tmp_path)
    votu = tmp_path / "votu.fasta"
    votu.write_text(">votu_a\nATGAAA\n>votu_b\nATGCCC\n")
    def genes(fasta, output, options):
        proteins = output / "proteins.faa"
        proteins.write_text(">votu_a_1 # 1 # 9 # 1 # ID=1_1;partial=00;\nMAG\n"
                            ">votu_a_2 # 10 # 18 # -1 # ID=1_2;partial=10;\nMGG\n")
        return proteins, {"1_1": {"votu_id": "votu_a", "gene_start": 1, "gene_end": 9, "gene_strand": "+", "partial": "00"},
                          "1_2": {"votu_id": "votu_a", "gene_start": 10, "gene_end": 18, "gene_strand": "-", "partial": "10"}}
    monkeypatch.setattr("ViOTUcluster.capsid._predict_genes", genes)
    summary_dir = tmp_path / "results/Summary/vOTU"
    summary_dir.mkdir(parents=True)
    (summary_dir / "vOTU.Abundance.csv").write_text("OTU,sample\nvotu_a,25\nvotu_b,75\n")
    run_capsid(config, tmp_path / "out", votu_fasta=votu, viotu_output=tmp_path / "results",
               screen_factory=Screen, encoder_factory=Encoder)
    rows = list(csv.DictReader((tmp_path / "out/votu_capsid_abundance.csv").open()))
    assert len(rows) == 2
    assert rows[0]["capsid_count"] == "2" and rows[0]["sample"] == "25"
    assert rows[1]["capsid_count"] == "0" and rows[1]["sample"] == "75"


def test_portable_annotation_heads_use_esm2_features_and_class_order(tmp_path):
    from ViOTUcluster.capsid_models import AnnotationHeads
    coef = np.zeros((2, 2, 1280), dtype=np.float32)
    coef[:, 1, 0] = 2
    np.savez(tmp_path / "FoldLabel.npz", coef=coef, intercept=np.zeros((2, 2)), classes=np.array(["A", "B"]),
             block=np.array(33), input_norm=np.array("L2"))
    x = np.zeros((1, 1280), dtype=np.float32)
    x[0, 0] = 5
    label, confidence = AnnotationHeads(tmp_path).predict(x)["FoldLabel"][0]
    assert label == "B"
    assert confidence == pytest.approx(1 / (1 + np.exp(-2)))


def test_assembly_heads_restore_seed_scaling_and_normalization(tmp_path):
    import torch
    from torch import nn
    from ViOTUcluster.capsid_models import AssemblyHeads
    plan = {"seeds": [17, 43]}
    for task in ("sasa", "diameter", "tnumber"):
        spec = {"hidden": [2], "dropout": 0.3}
        if task == "tnumber":
            spec["classes"] = ["1", "3"]
        plan[task] = spec
        for seed, scale in ((17, 1), (43, 3)):
            network = nn.Sequential(nn.Linear(1280, 2), nn.GELU(), nn.Dropout(0.3), nn.Linear(2, 2 if task == "tnumber" else 1))
            for parameter in network.parameters():
                nn.init.zeros_(parameter)
            network[-1].bias.data.fill_(1)
            folder = tmp_path / task / f"seed_{seed}"
            folder.mkdir(parents=True)
            torch.save({"task": task, "model": "esm2_joint", "target_scale": scale,
                        "mean": torch.ones(1280), "scale": torch.full((1280,), 2.),
                        "state_dict": {"net." + key: value for key, value in network.state_dict().items()}},
                       folder / "Checkpoint.private.pt")
    path = tmp_path / "Plan.json"
    path.write_text(json.dumps(plan))
    heads = AssemblyHeads(tmp_path, path)
    np.testing.assert_allclose(heads.predict("sasa", np.ones((3, 1280))), np.log1p(np.exp(1)) * 2, rtol=1e-6)
    np.testing.assert_allclose(heads.predict("tnumber", np.ones((3, 1280))), np.full((3, 2), 0.5))


def test_main_pipeline_continues_shared_discovery_and_propagates_downstream_failure(tmp_path, monkeypatch):
    from ViOTUcluster.pipeline import ViOTUclusterPipeline
    monkeypatch.setattr(ViOTUclusterPipeline, "_find_script_dir", lambda self: str(tmp_path))
    pipeline = ViOTUclusterPipeline(str(tmp_path), str(tmp_path), str(tmp_path), str(tmp_path),
                                    disable_binning=True, capsid_config=str(tmp_path / "config.json"))
    for method in ("validate_inputs", "setup_directories", "run_filter_contigs", "_prepare_unbinned_from_contigs"):
        monkeypatch.setattr(pipeline, method, lambda: True)
    calls = []
    monkeypatch.setattr(pipeline, "_run_module", lambda name, *args: calls.append(name) or True)
    def fail(*args, **kwargs):
        calls.append("downstream")
        raise RuntimeError("failed capsid inference")
    monkeypatch.setattr("ViOTUcluster.downstream.launch_downstream", fail)
    monkeypatch.setattr("ViOTUcluster.discovery.launch_discovery", lambda *args, **kwargs: calls.append("shared_discovery"))
    assert pipeline.run() == 1
    assert calls == ["shared_discovery", "downstream"]
    assert "Viral Prediction" not in calls and "Cross Validation" not in calls
