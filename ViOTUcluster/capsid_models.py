"""Inference with the unchanged S release and the ESM2 MLM + LoRA C model."""
from pathlib import Path

import numpy as np


class ScreenModel:
    def __init__(self, config):
        from esmcapsid.encoder import Encoder
        from esmcapsid.heads import ScreeningHeads

        self.encoder = Encoder(Path(config["s_model"]), config["device"])
        self.heads = ScreeningHeads(Path(config["s_model"]))
        self.max_tokens = config.get("screen_max_tokens", 1022)

    def predict(self, records):
        features, lengths, _ = self.encoder.encode(
            records, hidden_index=self.heads.hidden_index, max_tokens=self.max_tokens,
        )
        return (*self.heads.predict(features), lengths)

    def close(self):
        self.encoder.close()


class ESM2CapsidEncoder:
    """Capture raw blocks 28 and 33; exclude BOS/EOS and never truncate C input."""

    def __init__(self, config):
        import torch
        from transformers import AutoModelForMaskedLM, AutoTokenizer
        from peft import LoraConfig, inject_adapter_in_model
        from peft.utils.save_and_load import get_peft_model_state_dict, set_peft_model_state_dict
        from safetensors.torch import load_file

        self.device = config["device"]
        model, info = AutoModelForMaskedLM.from_pretrained(
            config["c_model"], local_files_only=True, torch_dtype=torch.float32,
            output_loading_info=True,
        )
        if any(info.get(key) for key in ("missing_keys", "unexpected_keys", "mismatched_keys", "error_msgs")):
            raise ValueError(f"C checkpoint does not load completely: {info}")
        if model.config.model_type != "esm" or model.config.hidden_size != 1280:
            raise ValueError("C must be the ESM2-650M MLM checkpoint (1280 dimensions)")
        if len(model.esm.encoder.layer) != 33:
            raise ValueError("C must have 33 ESM2 Transformer blocks")
        adapter = Path(config["c_adapter"])
        model = inject_adapter_in_model(LoraConfig.from_pretrained(adapter), model)
        disk = load_file(str(adapter / "adapter_model.safetensors"))
        result = set_peft_model_state_dict(model, disk)
        if result.unexpected_keys or any("lora_" in key for key in result.missing_keys):
            raise ValueError("C LoRA adapter does not match the MLM checkpoint")
        loaded = get_peft_model_state_dict(model)
        if set(loaded) != set(disk) or not all(torch.equal(value.cpu(), disk[key]) for key, value in loaded.items()):
            raise ValueError("C LoRA weights were not restored exactly")
        self.model = model.requires_grad_(False).eval().to(self.device)
        self.tokenizer = AutoTokenizer.from_pretrained(config["c_model"], local_files_only=True)
        self.captured = {}
        self.handles = []
        for block in (28, 33):
            self.handles.append(self.model.esm.encoder.layer[block - 1].register_forward_hook(self._hook(block)))

    def _hook(self, block):
        def capture(module, inputs, output):
            self.captured[block] = output[0].detach()
        return capture

    def encode(self, records):
        import contextlib
        import torch

        sequences = [record.sequence for record in records]
        encoded = self.tokenizer(sequences, padding=True, truncation=False, return_tensors="pt")
        for index, sequence in enumerate(sequences):
            if int(encoded["attention_mask"][index].sum()) != len(sequence) + 2:
                raise ValueError("C tokenizer residue positions do not match the input sequence")
        arguments = {key: value.to(self.device) for key, value in encoded.items()}
        self.captured.clear()
        autocast = contextlib.nullcontext()
        if self.device == "cuda":
            dtype = torch.bfloat16 if torch.cuda.is_bf16_supported() else torch.float16
            autocast = torch.autocast("cuda", dtype=dtype)
        with torch.inference_mode(), autocast:
            self.model.esm(**arguments)
        residue28, pooled28, pooled33 = [], [], []
        for index, sequence in enumerate(sequences):
            local = {}
            for block in (28, 33):
                features = self.captured[block][index, 1:len(sequence) + 1].float().cpu().numpy()
                if features.shape != (len(sequence), 1280) or not np.isfinite(features).all():
                    raise ValueError("C produced invalid residue embeddings")
                local[block] = features
            residue28.append(local[28])
            pooled28.append(local[28].mean(axis=0, dtype=np.float64).astype(np.float32))
            pooled33.append(local[33].mean(axis=0, dtype=np.float64).astype(np.float32))
        self.captured.clear()
        return np.stack(pooled33), np.stack(pooled28), residue28

    def close(self):
        import gc
        import torch

        for handle in self.handles:
            handle.remove()
        self.captured.clear()
        del self.model
        gc.collect()
        if self.device == "cuda":
            torch.cuda.empty_cache()


class AssemblyHeads:
    """The saved three-seed heads and training normalization; no refitting."""

    def __init__(self, root, plan):
        import json
        import torch
        from torch import nn

        self.config = json.loads(Path(plan).read_text())
        self.heads = {}
        for task in ("sasa", "diameter", "tnumber"):
            spec = self.config[task]
            self.heads[task] = []
            for seed in self.config["seeds"]:
                checkpoint = torch.load(Path(root) / task / f"seed_{seed}" / "Checkpoint.private.pt",
                                        map_location="cpu", weights_only=True)
                if checkpoint["task"] != task or checkpoint["model"] != "esm2_joint":
                    raise ValueError(f"Wrong assembly checkpoint for {task}")
                layers, width = [], 1280
                for index, hidden in enumerate(spec["hidden"]):
                    layers.append(nn.Linear(width, hidden))
                    if index == 0 and spec.get("layernorm_first", False):
                        layers.append(nn.LayerNorm(hidden))
                    layers.append(nn.GELU())
                    if index == 0:
                        layers.append(nn.Dropout(spec["dropout"]))
                    width = hidden
                layers.append(nn.Linear(width, len(spec["classes"]) if task == "tnumber" else 1))
                network = nn.Sequential(*layers)
                network.load_state_dict({key.removeprefix("net."): value
                                         for key, value in checkpoint["state_dict"].items()})
                network.eval()
                mean, scale = checkpoint["mean"], checkpoint["scale"]
                if mean.shape != (1280,) or scale.shape != (1280,) or not torch.isfinite(scale).all() or (scale <= 0).any():
                    raise ValueError(f"Invalid assembly normalization: {task}")
                self.heads[task].append((network, mean, scale, float(checkpoint["target_scale"])))

    def predict(self, task, features):
        import torch
        from torch.nn import functional as F

        x = torch.as_tensor(features, dtype=torch.float32)
        predictions = []
        with torch.inference_mode():
            for network, mean, scale, target_scale in self.heads[task]:
                parts = []
                for chunk in x.split(4096):
                    value = network((chunk - mean) / scale)
                    value = torch.softmax(value, dim=1) if task == "tnumber" else F.softplus(value.squeeze(-1)) * target_scale
                    parts.append(value.numpy())
                predictions.append(np.concatenate(parts))
        result = np.mean(predictions, axis=0)
        if not np.isfinite(result).all():
            raise ValueError(f"Invalid assembly predictions: {task}")
        return result


class AnnotationHeads:
    """Portable coefficients exported from the saved ESM2 block-33 CV probes."""

    def __init__(self, root):
        self.heads = {}
        for path in sorted(Path(root).glob("*.npz")):
            with np.load(path, allow_pickle=False) as data:
                if int(data["block"]) != 33 or str(data["input_norm"]) != "L2":
                    raise ValueError(f"Wrong C annotation representation: {path}")
                self.heads[path.stem] = (data["coef"].copy(), data["intercept"].copy(), data["classes"].copy())
        if not self.heads:
            raise ValueError(f"No portable ESM2 annotation heads in {root}")

    def predict(self, features):
        features = features / np.maximum(np.linalg.norm(features, axis=1, keepdims=True), 1e-12)
        result = {}
        for name, (coefficients, intercepts, classes) in self.heads.items():
            probabilities = []
            for coef, intercept in zip(coefficients, intercepts):
                logits = features @ coef.T + intercept
                if logits.shape[1] == 1 and len(classes) == 2:
                    logits = np.column_stack([np.zeros(len(logits)), logits[:, 0]])
                logits -= logits.max(axis=1, keepdims=True)
                values = np.exp(logits)
                probabilities.append(values / values.sum(axis=1, keepdims=True))
            scores = np.mean(probabilities, axis=0)
            labels = scores.argmax(axis=1)
            result[name] = [(str(classes[index]), float(score[index])) for index, score in zip(labels, scores)]
        return result
