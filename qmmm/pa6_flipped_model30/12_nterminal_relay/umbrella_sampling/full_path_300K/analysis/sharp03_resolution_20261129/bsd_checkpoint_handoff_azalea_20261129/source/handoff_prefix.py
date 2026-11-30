"""Verify immutable accepted native prefixes before continuing a relay history."""

from __future__ import annotations

import hashlib
import json
from pathlib import Path
from typing import Any


def validate_prefix(base: Path, row: dict[str, Any]) -> list[Path]:
    """Validate exactly three excluded stages and return their restart paths.

    Args:
        base: New isolated handoff directory with source-bound prefix evidence.
        row: Unchanged scientific window record from the original preparation.

    Returns:
        The three verified native restart paths in chronological order.

    Raises:
        ValueError: Identity, chronology, acceptance, or native source checks fail.
    """
    manifest = json.loads((base / "resume.json").read_text())
    label = row["label"]
    if (
        label not in manifest["labels"]
        or manifest["prefix_stage_count"] != 3
        or manifest["production_ps_before_handoff"] != 0.0
        or manifest["fixed_once_discard_ps"] != 5.0
        or manifest["scientific_protocol_changed"] is not False
    ):
        raise ValueError("Unapproved handoff identity or production chronology")
    hashes = manifest["prefix_files_sha256"]
    selected = {
        name: sha for name, sha in hashes.items() if name.startswith(label + "/")
    }
    if not selected:
        raise ValueError("Prefix identity manifest is empty")
    for name, sha in selected.items():
        path = (base / name).resolve(strict=True)
        if not path.is_relative_to(base.resolve()):
            raise ValueError("Prefix path escapes isolated handoff directory")
        if hashlib.sha256(path.read_bytes()).hexdigest() != sha:
            raise ValueError(f"Accepted prefix identity differs: {name}")
    inherited = json.loads((base / label / "inherited_window_status.json").read_text())
    if inherited["status"] != "failed" or len(inherited["stages"]) != 3:
        raise ValueError(
            "Source worker must have exactly three accepted stages and fail"
        )
    restarts = []
    for spec, previous in zip(row["stages"][:3], inherited["stages"], strict=True):
        if (
            spec["pmf_included"]
            or spec["steps"] != 2000
            or previous["stage"] != spec["label"]
            or previous["native_accepted"] is not True
            or previous["diagnostics_completed"] is not True
        ):
            raise ValueError("Accepted prefix chronology or scientific role differs")
        stage = base / label / spec["label"]
        acceptance = json.loads((stage / "acceptance.json").read_text())
        analysis = json.loads((stage / "analysis_acceptance.json").read_text())
        restart = stage / "restart.ncrst"
        if (
            acceptance["accepted"] is not True
            or acceptance["every_integration_step_SCC_converged"] is not True
            or acceptance["completed_steps"] != spec["steps"]
            or acceptance["frozen_outer_max_displacement_A"] != 0.0
            or analysis["accepted"] is not True
            or acceptance["checkpoint_sha256"]
            != selected.get(str(restart.relative_to(base)))
        ):
            raise ValueError("Native prefix acceptance or checkpoint identity differs")
        restarts.append(restart)
    return restarts
