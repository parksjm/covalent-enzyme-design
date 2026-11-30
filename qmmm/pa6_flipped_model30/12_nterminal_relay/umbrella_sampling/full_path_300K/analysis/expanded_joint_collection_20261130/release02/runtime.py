"""Pinned analysis runtime and operational journal shared by bounded controllers."""

from __future__ import annotations

import json
from pathlib import Path
import subprocess
import sys
from typing import Any

from nyl12_covalent.neb_umbrella_campaign import digest, write_json

BASE = Path(__file__).resolve().parent


def journal(phase: str, action: str) -> None:
    """Append before dependent actions; logging failures stop execution.

    Args:
        phase: Intent or outcome phase.
        action: Exact bounded action or result description.
    """
    subprocess.run(
        [
            sys.executable,
            str(BASE / "record_agent_action.py"),
            "--log",
            str(BASE / "actions.jsonl"),
            "--agent",
            "expanded_joint_collection",
            "--phase",
            phase,
            "--action",
            action,
            "--permission-mode",
            "escalated",
            "--reason",
            "PIauthorized repaired180 subset and expanded192 exact-pool analysis",
            "--rollback",
            "Preserve native data and all attempts; stop only this identified derived process",
        ],
        check=True,
    )


def verify() -> dict[str, Any]:
    """Validate entire frozen dependency closure and immutable configuration.

    Returns:
        Frozen controller and scientific source configuration.
    """
    manifest = BASE / "source_pins.json"
    if digest(manifest) != (BASE / "source_pins.sha256").read_text().strip():
        raise ValueError("Source manifest changed")
    for name, expected in json.loads(manifest.read_text()).items():
        if digest(Path(name)) != expected:
            raise ValueError("Frozen dependency changed:" + name)
    return json.loads((BASE / "config.json").read_text())


def failure(error: Exception) -> None:
    """Record an explicit failed controller result without changing native jobs.

    Args:
        error: Preserved orchestration, acceptance or solver error.
    """
    write_json(
        BASE / "failure.json",
        dict(
            error_type=type(error).__name__,
            error=str(error),
            scientific_acceptance=False,
        ),
    )
    journal("outcome", f"FAILED {type(error).__name__}: {error}; native work preserved")
