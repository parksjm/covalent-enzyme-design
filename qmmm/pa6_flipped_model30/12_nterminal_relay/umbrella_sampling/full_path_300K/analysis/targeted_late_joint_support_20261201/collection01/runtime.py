"""Frozen native-host analysis runtime with append-only operational journaling."""

from __future__ import annotations
import json
from pathlib import Path
import subprocess
import sys
from nyl12_covalent.neb_umbrella_campaign import digest

BASE = Path(__file__).resolve().parent


def journal(phase: str, action: str) -> None:
    """Record bounded controller intent/outcome before dependent operations."""
    subprocess.run(
        [
            sys.executable,
            str(BASE / "record_agent_action.py"),
            "--log",
            str(BASE / "actions.jsonl"),
            "--agent",
            "targeted_late_collection_20261201",
            "--phase",
            phase,
            "--action",
            action,
            "--permission-mode",
            "escalated",
            "--reason",
            "PIapproved targeted joint-support sampling and exact mixed-bias analysis",
            "--rollback",
            "Preserve all artifacts; stop only identified derived controller",
        ],
        check=True,
    )


def verify() -> dict:
    """Require all frozen source, baseline, proof and native input identities."""
    path = BASE / "source_pins.json"
    if digest(path) != (BASE / "source_pins.sha256").read_text().strip():
        raise ValueError("Source manifest changed")
    for name, expected in json.loads(path.read_text()).items():
        if digest(Path(name)) != expected:
            raise ValueError("Frozen source/input changed: " + name)
    return json.loads((BASE / "config.json").read_text())
