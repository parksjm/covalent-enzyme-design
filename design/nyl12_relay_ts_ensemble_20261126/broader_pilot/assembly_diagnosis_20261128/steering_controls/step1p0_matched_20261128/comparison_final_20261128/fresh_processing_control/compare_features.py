"""Compare actual native features and structures after fresh preprocessing."""

from __future__ import annotations

import argparse
import hashlib
import json
from pathlib import Path

import numpy as np


def feature_hashes(target: Path, seed: int) -> dict:
    """Hash every actual tensor with matched dataset seed, without inference."""
    import torch
    from pytorch_lightning import seed_everything
    from boltz.data.module.inferencev2 import Boltz2InferenceDataModule
    from boltz.data.types import Manifest

    torch.set_num_threads(1)
    seed_everything(seed)
    manifest = Manifest.load(target / "manifest.json")
    module = Boltz2InferenceDataModule(
        manifest=manifest,
        target_dir=target / "structures",
        msa_dir=target / "msa",
        mol_dir=Path("/data/jpc/code/boltz/mols"),
        num_workers=0,
        constraints_dir=target / "constraints",
        template_dir=target / "templates",
        extra_mols_dir=target / "mols",
    )
    features = module.predict_dataloader().dataset[0]
    return {
        key: {
            "shape": list(value.shape),
            "dtype": str(value.dtype),
            "sha256": hashlib.sha256(value.cpu().numpy().tobytes()).hexdigest(),
        }
        for key, value in features.items()
        if isinstance(value, torch.Tensor)
    }


def main(config_path: Path) -> None:
    """Retain processed archive equality and actual tensor comparisons."""
    config = json.loads(config_path.read_text())
    old = json.loads(Path(config["source_receipt"]).read_text())
    name = Path(old["command"][2]).stem
    staged = (
        Path(old["command"][old["command"].index("--out_dir") + 1])
        / f"boltz_results_{name}"
    )
    fresh = Path(config["output"]) / f"boltz_results_{name}"
    before, after = (
        feature_hashes(staged / "processed", old["seed"]),
        feature_hashes(fresh / "processed", old["seed"]),
    )
    structures = {}
    for path in (staged / "processed/structures").glob("*.npz"):
        other = fresh / "processed/structures" / path.name
        with (
            np.load(path, allow_pickle=False) as left,
            np.load(other, allow_pickle=False) as right,
        ):
            structures[path.name] = {
                key: {
                    "shape_before": list(left[key].shape),
                    "shape_after": list(right[key].shape),
                    "array_equal": bool(np.array_equal(left[key], right[key])),
                }
                for key in left.files
            }
    result = {
        "actual_seed": old["seed"],
        "staged_processed": str(staged),
        "fresh_processed": str(fresh),
        "feature_tensors": {
            key: {
                "staged": before.get(key),
                "fresh": after.get(key),
                "equal": before.get(key) == after.get(key),
            }
            for key in sorted(before.keys() | after.keys())
        },
        "processed_structure_arrays": structures,
        "caveat": "Diagnostic dataset featurization is reseeded independently; it does not recover inference initial noise. CLI seed occurs before process_inputs; different RNG consumption remains possible.",
    }
    (config_path.parent / "feature_structure_comparison.json").write_text(
        json.dumps(result, indent=2) + "\n"
    )


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("config", type=Path)
    main(parser.parse_args().config)
