"""Explicit finite-cohort lineage and canonical all-parent RMSD callbacks."""

from __future__ import annotations

import hashlib
import json
from pathlib import Path
import subprocess
import sys
from typing import Any


def load_cohort(path: Path | None, count: int) -> dict[str, dict[str, Any]]:
    """Read every authorized case's profile, parent and genotype attributes."""
    if path is None:
        raise ValueError("Explicit cohort manifest required")
    rows = json.loads(path.read_text())["cases"]
    result = {row["case_id"]: row for row in rows}
    if len(rows) != count or len(result) != count:
        raise ValueError("Cohort manifest must contain every unique expected case")
    for name, row in result.items():
        if Path(name).name != name or name in {".", ".."}:
            raise ValueError("Unsafe cohort case identity")
        if not row["candidate"] or not isinstance(row["seed"], int):
            raise ValueError("Explicit candidate and seed required")
        if row["candidate"] != "WT":
            for field in ("profile_ids", "source_parents", "strata", "mutation_count"):
                if field not in row:
                    raise ValueError(f"Missing profile-aware lineage: {field}")
    return result


def collect_rmsd(
    root: Path,
    output: Path,
    amber: Path,
    reports: list[dict[str, Any]],
    parents: Path | None,
    source_parents: Path | None,
) -> dict[str, Any]:
    """Run the existing mapped all-parent RMSD CLI on completed native/Amber pairs.

    Args:
        root: Project containing the qualified comparison CLI.
        output: Metrics output with biological before/after views.
        amber: Source Amber workstream containing canonical pair proofs.
        reports: Explicit terminal case outcomes, including quarantined failures.
        parents: Original design parent manifest; never reconstructed from IDs.
        source_parents: Explicit candidate to parent mapping, WT mapped to null.

    Returns:
        Comparison process receipt or explicit zero-completed-model report.
    """
    if parents is None or source_parents is None:
        raise ValueError("Explicit parent manifest and source-parent map required")
    mapping = json.loads(source_parents.read_text())
    complete = [row["case"] for row in reports if row["status"] == "completed"]
    if not complete:
        return {"status": "no_completed_native_Amber_pairs", "model_count": 0}
    selected = {name.rsplit("_seed_", 1)[0] for name in complete}
    if not selected <= mapping.keys():
        raise ValueError("Source-parent mapping omits a completed candidate")
    for name in complete:
        base = amber / name / "amber"
        pair = json.loads((base / "physical_pairing.json").read_text())
        relabel = json.loads((base / "canonicalization_receipt.json").read_text())
        actual = pair["physical_alpha_to_beta"]
        translated = {
            alpha: relabel["actual_to_derived_beta_chain"][beta]
            for alpha, beta in actual.items()
        }
        if translated != dict(zip("ABCD", "EFGH", strict=True)):
            raise ValueError("Canonical physical pairing proof failed")
        proof = {
            "physical_pairs_verified": True,
            "physical_pairs": translated,
            "input_sha256": {
                str(path): hashlib.sha256(path.read_bytes()).hexdigest()
                for path in (
                    base / "physical_pairing.json",
                    base / "canonicalization_receipt.json",
                )
            },
        }
        target = output / "inspection" / name / "physical_pairing.json"
        target.write_text(json.dumps(proof, indent=2) + "\n")
    effective = output / "completed_source_parents.json"
    effective.write_text(
        json.dumps({key: mapping[key] for key in sorted(selected)}, indent=2) + "\n"
    )
    destination = output / "all_parent_RMSD"
    command = [
        sys.executable,
        str(root / "scripts/analyze_design_structure_comparison.py"),
        "--manifest",
        str(parents),
        "--inspection",
        str(output / "inspection"),
        "--output",
        str(destination),
        "--source-parents",
        str(effective),
        "--expected-models",
        str(len(complete)),
    ]
    with (output / "all_parent_RMSD.log").open("x") as log:
        result = subprocess.run(
            command, stdout=log, stderr=subprocess.STDOUT, check=False
        )
    receipt = {
        "command": command,
        "exit_status": result.returncode,
        "model_count": len(complete),
    }
    (output / "all_parent_RMSD_process.json").write_text(
        json.dumps(receipt, indent=2) + "\n"
    )
    result.check_returncode()
    return receipt
