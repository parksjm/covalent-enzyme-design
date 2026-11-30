"""One-manifest trajectory extraction and comparison orchestration."""

from __future__ import annotations

import json
from pathlib import Path
from typing import Any

from .design_md_comparison import compare, digest
from .design_md_geometry_producer import produce


def run_manifest(manifest: dict[str, Any], output: Path) -> dict[str, Any]:
    """Produce geometry and compare all replicas from one retained raw-input manifest.

    Args:
        manifest: Comparison settings and replica producer configurations.
        output: New analysis-only artifact directory.

    Returns:
        Comparison result; no dynamics or scheduler command is executed.
    """
    output.mkdir(parents=True, exist_ok=False)
    (output / "run_manifest.json").write_text(json.dumps(manifest, indent=2) + "\n")
    comparison = dict(manifest["comparison"])
    comparison["replicas"] = []
    for replica in manifest["replicas"]:
        name = replica["name"]
        if not name or Path(name).name != name or name in {".", ".."}:
            raise ValueError("Safe replica name required")
        target = output / name
        produce(replica["producer"], target)
        receipt_path = target / "qualification.json"
        receipt = json.loads(receipt_path.read_text())
        comparison["replicas"].append(
            {
                "name": name,
                "cohort": replica["cohort"],
                "seed": replica["producer"]["seed"],
                "geometry": receipt["geometry"],
                "qualification": {
                    "path": str(receipt_path.resolve()),
                    "sha256": digest(receipt_path),
                },
            }
        )
    (output / "comparison_manifest.json").write_text(
        json.dumps(comparison, indent=2) + "\n"
    )
    result = compare(comparison)
    (output / "comparison.json").write_text(
        json.dumps(result, indent=2, allow_nan=False) + "\n"
    )
    return result
