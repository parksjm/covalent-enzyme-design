"""Explicit provenance, readiness and GPU ownership for matched native workflows."""

from __future__ import annotations

import hashlib
import json
import os
from pathlib import Path
import subprocess
import sys
import time
from typing import Any


THREAD_ENV = {
    key: "1"
    for key in (
        "OMP_NUM_THREADS",
        "OPENBLAS_NUM_THREADS",
        "MKL_NUM_THREADS",
        "NUMEXPR_NUM_THREADS",
    )
}


def digest(path: Path) -> str:
    """Hash one declared artifact with bounded memory."""
    value = hashlib.sha256()
    with path.open("rb") as handle:
        for block in iter(lambda: handle.read(1048576), b""):
            value.update(block)
    return value.hexdigest()


def write(path: Path, value: Any) -> None:
    """Atomically publish strict JSON so persistent readers see complete records."""
    path.parent.mkdir(parents=True, exist_ok=True)
    temporary = path.with_name(path.name + ".publishing")
    temporary.write_text(json.dumps(value, indent=2, allow_nan=False) + "\n")
    temporary.replace(path)


def verify(pins: dict[str, str]) -> None:
    """Reject any missing or changed explicit scientific/runtime input."""
    if not pins:
        raise ValueError("Explicit source/input pins required")
    for name, expected in pins.items():
        if digest(Path(name)) != expected:
            raise ValueError(f"Source/input changed: {name}")


def ready(
    path: Path, *, failure: Path | None = None, timeout_hours: float = 24
) -> dict:
    """Wait for an explicit ready/failed receipt; never substitute a provider."""
    deadline = time.monotonic() + timeout_hours * 3600
    while time.monotonic() < deadline:
        if path.exists():
            result = json.loads(path.read_text())
            if result["status"] == "ready":
                verify(result["input_sha256"])
                return result
            if result["status"] == "failed":
                raise RuntimeError(f"Prerequisite failed: {path}: {result}")
        if failure is not None and failure.exists():
            state = json.loads(failure.read_text())
            if state["status"] == "failed":
                raise RuntimeError(f"Prerequisite process failed: {failure}")
        time.sleep(30)
    raise TimeoutError(f"Prerequisite did not become ready: {path}")


def journal(config: dict, phase: str, action: str, result: str) -> None:
    """Append an audit event before/after authorized work."""
    root = Path(config["root"])
    subprocess.run(
        [
            sys.executable,
            str(root / "scripts/record_agent_action.py"),
            "--log",
            str(root / "output_agent_actions/20261021.jsonl"),
            "--agent",
            "matched_predictor_comparison",
            "--phase",
            phase,
            "--action",
            action,
            "--permission-mode",
            "escalated",
            "--reason",
            result,
            "--rollback",
            "Preserve all independent failures; no implicit method/seed fallback",
        ],
        check=True,
    )


def require_idle(gpu_uuid: str) -> None:
    """Fail if the assigned physical GPU has any compute process."""
    rows = subprocess.check_output(
        [
            "nvidia-smi",
            "--query-compute-apps=gpu_uuid,pid",
            "--format=csv,noheader,nounits",
        ],
        text=True,
    )
    if any(row.split(",")[0].strip() == gpu_uuid for row in rows.splitlines()):
        raise RuntimeError(f"Assigned GPU is occupied: {gpu_uuid}")


def environment(runtime: dict, gpu_uuid: str) -> dict[str, str]:
    """Activate only explicit interpreter tools and bounded CPU feeds."""
    return {
        **os.environ,
        **THREAD_ENV,
        "CUDA_VISIBLE_DEVICES": gpu_uuid,
        "BOLTZ_MMSEQS_DB_DIR": "/data/boltz_db",
        "PATH": str(Path(runtime["python"]).parent)
        + ":/data/jpc/enzyme-substrate-modeling/.pixi/envs/colabfold/bin:"
        + os.environ["PATH"],
    }
