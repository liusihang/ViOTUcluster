#!/usr/bin/env python3
"""Export saved CuML probes to NumPy coefficients; no refitting."""
import argparse
import pickle
from pathlib import Path

import numpy as np


def export(source, output):
    output.mkdir(parents=True, exist_ok=False)
    for task in sorted(source.iterdir()):
        root = task / "random"
        files = sorted(root.glob("fold*.private.pkl"))
        if not files:
            continue
        coefficients, intercepts, classes = [], [], None
        for path in files:
            # Only load trusted, locally generated research checkpoints.
            payload = pickle.loads(path.read_bytes())
            if payload["state"] != "block33" or payload["input_norm"] != "L2":
                raise ValueError(f"Unexpected source representation: {path}")
            if classes is not None and classes != payload["classes"]:
                raise ValueError(f"Inconsistent class ordering: {path}")
            classes = payload["classes"]
            model = payload["model"]
            coef = np.asarray(model.coef_, dtype=np.float32)
            intercept = np.asarray(model.intercept_, dtype=np.float32).reshape(-1)
            if coef.shape[1] != 1280:
                raise ValueError(f"Expected 1280 input features: {path}")
            coefficients.append(coef)
            intercepts.append(intercept)
        np.savez_compressed(output / f"{task.name}.npz", coef=np.stack(coefficients),
                            intercept=np.stack(intercepts), classes=np.asarray(classes, dtype=str),
                            block=np.array(33), input_norm=np.array("L2"))
    if not list(output.glob("*.npz")):
        raise ValueError(f"No saved block-33 probes under {source}")


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--source", type=Path, required=True, help="probes/esm2_joint/block33 from the existing benchmark")
    parser.add_argument("--output", type=Path, required=True, help="New directory for portable heads")
    args = parser.parse_args()
    export(args.source, args.output)
