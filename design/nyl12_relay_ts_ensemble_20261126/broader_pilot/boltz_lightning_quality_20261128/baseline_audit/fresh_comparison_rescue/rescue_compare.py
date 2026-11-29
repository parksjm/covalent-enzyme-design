"""CPU-only recovery of actual features and serialized NPZ member payloads."""

from __future__ import annotations

import argparse
import hashlib
import importlib.util
import json
from pathlib import Path
from typing import Any, Callable
from zipfile import ZipFile


def digest(path: Path) -> str:
    """Return a retained file's SHA-256."""
    value = hashlib.sha256()
    with path.open("rb") as handle:
        for block in iter(lambda: handle.read(1048576), b""):
            value.update(block)
    return value.hexdigest()


def payloads(path: Path, project_root: Path, expected_sha256: str) -> dict:
    """Hash decompressed .npy bytes from an already-hashed own-project NPZ.

    Object arrays remain serialized bytes; no pickle or array reader is invoked.
    """
    if (
        not path.resolve().is_relative_to(project_root.resolve())
        or digest(path) != expected_sha256
    ):
        raise ValueError("Require known own-project archive with its exact SHA-256")
    output = {}
    with ZipFile(path) as archive:
        for member in archive.infolist():
            if member.is_dir() or not member.filename.endswith(".npy"):
                raise ValueError("Expected NPZ .npy members only")
            value = hashlib.sha256()
            with archive.open(member) as handle:
                for block in iter(lambda: handle.read(1048576), b""):
                    value.update(block)
            output[member.filename] = {
                "uncompressed_bytes": member.file_size,
                "sha256": value.hexdigest(),
            }
    return output


def compare(
    config_path: Path, output: Path, loader: Callable[[Path, int], dict]
) -> dict[str, Any]:
    """Compare retained prediction inputs without altering either inference."""
    if output.exists():
        raise FileExistsError(output)
    config = json.loads(config_path.read_text())
    root = Path(config["root"])
    old = json.loads(Path(config["source_receipt"]).read_text())
    current = json.loads((config_path.parent / "process_receipt.json").read_text())
    qc = json.loads((config_path.parent / "chemical_QC.json").read_text())
    name = Path(old["command"][2]).stem
    staged = (
        Path(old["command"][old["command"].index("--out_dir") + 1])
        / f"boltz_results_{name}/processed"
    )
    fresh = Path(config["output"]) / f"boltz_results_{name}/processed"
    arrays, hashes = {}, {}
    for source in sorted((staged / "structures").glob("*.npz")):
        target = fresh / "structures" / source.name
        for path in (source, target):
            hashes[str(path)] = digest(path)
        left, right = (
            payloads(source, root, hashes[str(source)]),
            payloads(target, root, hashes[str(target)]),
        )
        arrays[source.name] = {
            key: {
                "staged": left.get(key),
                "fresh": right.get(key),
                "serialized_payload_equal": left.get(key) == right.get(key),
            }
            for key in sorted(left.keys() | right.keys())
        }
    before, after = loader(staged, old["seed"]), loader(fresh, old["seed"])
    report = {
        "candidate": old["candidate"],
        "actual_seed": old["seed"],
        "prediction_exit_status": current["exit_status"],
        "chemical_QC_accepted": qc["accepted"],
        "actual_features": {
            key: {
                "staged": before.get(key),
                "fresh": after.get(key),
                "equal": before.get(key) == after.get(key),
            }
            for key in sorted(before.keys() | after.keys())
        },
        "processed_NPZ_serialized_members": arrays,
        "archive_sha256_before_read": hashes,
        "object_member_interpretation": "Serialized decompressed payload equality only, not semantic object equality; never unpickled by this extractor.",
        "inference_caveat": "No inference rerun. Feature extraction is independently reseeded and does not recover or prove identical model initial noise. No cache-causality conclusion.",
    }
    output.parent.mkdir(parents=True, exist_ok=True)
    output.write_text(json.dumps(report, indent=2) + "\n")
    return report


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("config", type=Path)
    parser.add_argument("output", type=Path)
    args = parser.parse_args()
    cfg = json.loads(args.config.read_text())
    path = Path(cfg["comparison_script"])
    if digest(path) != cfg["input_sha256"][str(path)]:
        raise ValueError("Frozen native feature extractor changed")
    spec = importlib.util.spec_from_file_location("frozen_native_features", path)
    if spec is None or spec.loader is None:
        raise ImportError(path)
    module = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(module)
    result = compare(args.config, args.output, module.feature_hashes)
    print(
        json.dumps(
            {
                "candidate": result["candidate"],
                "seed": result["actual_seed"],
                "changed_tensors": [
                    key
                    for key, value in result["actual_features"].items()
                    if not value["equal"]
                ],
                "changed_serialized_members": {
                    name: [
                        key
                        for key, value in members.items()
                        if not value["serialized_payload_equal"]
                    ]
                    for name, members in result[
                        "processed_NPZ_serialized_members"
                    ].items()
                },
            },
            indent=2,
        )
    )
