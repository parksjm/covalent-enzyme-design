"""Verify predecessor processes drained and harvest late scientific receipts."""

from __future__ import annotations

import hashlib
import json
from pathlib import Path
import subprocess
from typing import Any

SCIENCE = {"canonicalization", "amber", "ipsae2"}


def drain_snapshot(plan: dict[str, Any], state: dict[str, Any]) -> dict[str, Any]:
    """Check submitted process lifecycles and preserve late native results.

    Args:
        plan: Frozen predecessor plan identifying process/scientific receipts.
        state: Predecessor native execution state, possibly budget-terminal.

    Returns:
        Explicit readiness, outstanding processes, and hash-bound endpoint harvest.
    """
    outstanding, processes, harvest = [], {}, []
    for case in plan["cases"]:
        cid = case["case_id"]
        stages = state["cases"].get(cid, {})
        for name in SCIENCE:
            spec = case["stages"][name]
            if "process_status" not in spec:
                continue
            path = Path(spec["process_status"])
            if path.exists():
                value = json.loads(path.read_text())
                processes[str(path)] = {
                    "exit_status": value["exit_status"],
                    "sha256": hashlib.sha256(path.read_bytes()).hexdigest(),
                }
                if value["exit_status"] is None:
                    outstanding.append(str(path))
            elif stages.get(name, {}).get("status") == "submitted":
                outstanding.append(str(path))
        endpoint = Path(case["stages"]["endpoint_qc"]["receipt"])
        score = Path(case["stages"]["ipsae2"]["receipt"])
        if endpoint.exists():
            value = json.loads(endpoint.read_text())
            harvest.append(
                {
                    "case_id": cid,
                    "receipt": str(endpoint),
                    "receipt_sha256": hashlib.sha256(endpoint.read_bytes()).hexdigest(),
                    "late_relative_to_controller": stages.get("endpoint_qc", {}).get(
                        "status"
                    )
                    != "completed",
                    "force_converged": value["force_converged"],
                    "chemical_after_accepted": value["chemical_after_accepted"],
                    "endpoint_assembly_accepted": value["endpoint_assembly_accepted"],
                    "native_score": str(score) if score.exists() else None,
                    "native_score_sha256": hashlib.sha256(
                        score.read_bytes()
                    ).hexdigest()
                    if score.exists()
                    else None,
                }
            )
    terminal = state["status"] in {
        "completed",
        "completed_with_failures",
        "budget_exhausted",
    }
    return {
        "controller_terminal": terminal,
        "controller_status": state["status"],
        "processes_drained": not outstanding,
        "ready_for_GPU_guard": terminal and not outstanding,
        "outstanding_process_status": sorted(set(outstanding)),
        "process_evidence": processes,
        "endpoint_harvest": harvest,
        "interpretation": "Late endpoints supplement original immutable cutoff report; force/chemistry/assembly stay separate.",
    }


def require_idle_gpus(runtime_path: Path) -> list[dict[str, Any]]:
    """Run exact pinned native CUDA/holder guards before releasing shared resources.

    Args:
        runtime_path: Existing qualified explicit two-UUID transport contract.

    Returns:
        Native guard evidence for both GPUs; failure raises rather than substituting.
    """
    runtimes = json.loads(runtime_path.read_text())
    reports = []
    for uuid, spec in runtimes.items():
        for path, expected in spec["input_sha256"].items():
            if hashlib.sha256(Path(path).read_bytes()).hexdigest() != expected:
                raise ValueError(f"GPU guard source changed:{path}")
        process = subprocess.run(
            spec["command"], capture_output=True, text=True, timeout=60, check=False
        )
        if process.returncode:
            raise RuntimeError(
                f"GPU not drained or guard failed:{uuid}:exit={process.returncode}:{process.stderr[-500:]}"
            )
        report = json.loads(process.stdout)
        if report["accepted"] is not True or report["allocation_verified"] is not True:
            raise ValueError("Exact native CUDA guard did not qualify idle allocation")
        reports.append(report)
    return reports
