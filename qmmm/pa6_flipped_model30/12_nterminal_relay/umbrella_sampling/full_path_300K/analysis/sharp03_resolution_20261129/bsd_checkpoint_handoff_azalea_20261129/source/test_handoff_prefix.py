"""Regression gates for source-preserving accepted-prefix continuations."""

from __future__ import annotations

import hashlib
import json
from pathlib import Path
from typing import Any

import pytest

from handoff_prefix import validate_prefix


def fixture_prefix(base: Path) -> tuple[dict[str, Any], dict[str, Any]]:
    """Create a small chronological prefix with native and parity receipts."""
    row: dict[str, Any] = {"label": "bridge_02_OG1", "stages": []}
    manifest: dict[str, Any] = {
        "labels": [row["label"]],
        "prefix_stage_count": 3,
        "production_ps_before_handoff": 0.0,
        "fixed_once_discard_ps": 5.0,
        "scientific_protocol_changed": False,
        "prefix_files_sha256": {},
    }
    previous = []
    for index in range(3):
        name = f"{index + 1:02d}_excluded"
        row["stages"].append({"label": name, "steps": 2000, "pmf_included": False})
        stage = base / row["label"] / name
        stage.mkdir(parents=True)
        restart = stage / "restart.ncrst"
        restart.write_text(f"accepted coordinates and velocities {index}")
        acceptance = {
            "accepted": True,
            "every_integration_step_SCC_converged": True,
            "completed_steps": 2000,
            "frozen_outer_max_displacement_A": 0.0,
            "checkpoint_sha256": hashlib.sha256(restart.read_bytes()).hexdigest(),
        }
        (stage / "acceptance.json").write_text(json.dumps(acceptance))
        (stage / "analysis_acceptance.json").write_text('{"accepted": true}')
        previous.append(
            {"stage": name, "native_accepted": True, "diagnostics_completed": True}
        )
        for path in stage.iterdir():
            manifest["prefix_files_sha256"][str(path.relative_to(base))] = (
                hashlib.sha256(path.read_bytes()).hexdigest()
            )
    (base / row["label"] / "inherited_window_status.json").write_text(
        json.dumps({"status": "failed", "stages": previous})
    )
    return row, manifest


def test_preserves_exact_restart_order(tmp_path: Path) -> None:
    """Accepted restart coordinates retain chronological order and identity."""
    row, manifest = fixture_prefix(tmp_path)
    (tmp_path / "resume.json").write_text(json.dumps(manifest))
    result = validate_prefix(tmp_path, row)
    assert [p.parent.name for p in result] == [s["label"] for s in row["stages"]]
    assert result[-1].read_text().endswith("2")


@pytest.mark.parametrize(
    "change",
    [
        "unapproved",
        "production",
        "discard",
        "empty",
        "altered",
        "escape",
        "source_running",
        "chronology",
        "native_acceptance",
        "checkpoint",
    ],
)
def test_rejects_invalid_handoff(tmp_path: Path, change: str) -> None:
    """Invalid scientific or provenance gates fail before any continuation."""
    row, manifest = fixture_prefix(tmp_path)
    if change == "unapproved":
        manifest["labels"] = []
    elif change == "production":
        manifest["production_ps_before_handoff"] = 5.0
    elif change == "discard":
        manifest["fixed_once_discard_ps"] = 0.0
    elif change == "empty":
        manifest["prefix_files_sha256"] = {}
    elif change == "altered":
        (
            tmp_path / row["label"] / row["stages"][2]["label"] / "restart.ncrst"
        ).write_text("altered")
    elif change == "escape":
        outside = tmp_path.parent / "outside.ncrst"
        outside.write_text("outside")
        manifest["prefix_files_sha256"][row["label"] + "/../../outside.ncrst"] = "x"
    elif change == "source_running":
        (tmp_path / row["label"] / "inherited_window_status.json").write_text(
            json.dumps({"status": "running", "stages": []})
        )
    elif change == "chronology":
        row["stages"][1]["pmf_included"] = True
    else:
        path = tmp_path / row["label"] / row["stages"][1]["label"] / "acceptance.json"
        value = json.loads(path.read_text())
        value["accepted" if change == "native_acceptance" else "checkpoint_sha256"] = (
            False
        )
        path.write_text(json.dumps(value))
        manifest["prefix_files_sha256"][str(path.relative_to(tmp_path))] = (
            hashlib.sha256(path.read_bytes()).hexdigest()
        )
    (tmp_path / "resume.json").write_text(json.dumps(manifest))
    with pytest.raises(ValueError):
        validate_prefix(tmp_path, row)
