"""Numerical status views derived from immutable native prediction receipts."""

from __future__ import annotations

from datetime import datetime, timezone
import json
from pathlib import Path
import subprocess
from typing import Any

COMPARISON_GATES = (
    "process_completed",
    "Amber_force_converged",
    "chemical_after_accepted",
    "endpoint_assembly_accepted",
    "native_ipsae2_completed",
    "positive_phi_comparison_completed",
    "ranking_completed",
)


def _read(path: Path) -> dict[str, Any]:
    payload = json.loads(path.read_text())
    if not isinstance(payload, dict):
        raise ValueError(f"Expected JSON object: {path}")
    return payload


def summarize_native_release(release_path: Path, job_path: Path) -> dict[str, Any]:
    """Read actual native case receipts and owned controller liveness.

    Args:
        release_path: Explicit finite cohort release, retaining all original paths.
        job_path: Standard launcher's authoritative controller process record.

    Returns:
        Numerical status only, without raw sequences or configuration payloads.
        Running receipt counts remain distinct from current tmux liveness.
    """
    release, job = _read(release_path), _read(job_path)
    process = subprocess.run(
        ["tmux", "has-session", "-t", f"={job['session_name']}"],
        capture_output=True,
        text=True,
        check=False,
    )
    if process.returncode not in (0, 1):
        raise RuntimeError(f"tmux health check failed: {process.stderr}")
    rows = [c for c in release["cases"] if c["candidate"] != "WT"]
    counts = dict.fromkeys(
        (
            "expected",
            "started",
            "completed",
            "physically_accepted",
            "physically_rejected",
            "running_receipts",
            "dispatch_nonzero",
            "unstarted",
        ),
        0,
    )
    counts["expected"] = len(rows)
    for case in rows:
        native = Path(case["native_prediction"])
        if native.exists():
            receipt = _read(native)
            counts["started"] += 1
            counts["completed"] += receipt.get("exit_status") == 0
            counts["running_receipts"] += receipt["status"] == "running"
        assessment = Path(case["assessment"])
        if assessment.exists():
            accepted = _read(assessment)["physically_accepted"]
            if type(accepted) is not bool:
                raise ValueError("Native physical acceptance must be Boolean")
            counts["physically_accepted" if accepted else "physically_rejected"] += 1
        dispatch = Path(case["dispatch_process"])
        if dispatch.exists():
            counts["dispatch_nonzero"] += _read(dispatch)["exit_status"] != 0
    counts["unstarted"] = counts["expected"] - counts["started"]
    gate = Path(release["expansion_gate"])
    comparison = _read(gate) if gate.exists() else None
    controller = Path(release["run"]) / "status.json"
    terminal = Path(release["run"]) / "terminal.json"
    alive = process.returncode == 0
    return {
        "schema_version": 1,
        "observed_utc": datetime.now(timezone.utc).isoformat(),
        "release_path": str(release_path.resolve()),
        "controller_job_path": str(job_path.resolve()),
        "controller_session": job["session_name"],
        "controller_tmux_alive": alive,
        "controller_exit_status": job["exit_status"],
        "controller_state": _read(controller)["status"]
        if controller.exists()
        else None,
        "controller_terminal": _read(terminal) if terminal.exists() else None,
        "controller_process_unresolved": job["exit_status"] is None and not alive,
        "canary_comparison_complete": comparison is not None
        and all(comparison.get(key) is True for key in COMPARISON_GATES),
        "canary_gate_path": str(gate),
        "new_native_cases": counts,
        "adopted_WT_cases": sum(c["candidate"] == "WT" for c in release["cases"]),
        "prediction_cutoff": release["prediction_cutoff"],
        "overall_cutoff": release["overall_cutoff"],
        "scientific_interpretation": "Native physical acceptance is separate from catalytic utility or activity.",
    }
