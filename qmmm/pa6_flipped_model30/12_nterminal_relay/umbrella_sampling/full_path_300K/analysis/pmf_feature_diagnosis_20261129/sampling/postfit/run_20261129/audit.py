"""Reuse the tested sidecar append-only journal interface."""

from pathlib import Path
import subprocess
import sys

WORK = Path(__file__).resolve().parent
ROOT = Path("/data/jpc/covalent-enzyme-design")


def journal(phase: str, action: str) -> None:
    """Stop dependent mutations if the active append-only journal fails."""
    subprocess.run(
        [
            sys.executable,
            str(WORK / "record_agent_action.py"),
            "--log",
            str(ROOT / "output_agent_actions/20261021.jsonl"),
            "--agent",
            "pmf_sampling_sidecar",
            "--phase",
            phase,
            "--action",
            action,
            "--permission-mode",
            "escalated",
            "--reason",
            "Authorized24worker compact checkpoint collection",
            "--rollback",
            "Retain sources/failed artifacts; no native writes or MD signals",
        ],
        check=True,
    )
