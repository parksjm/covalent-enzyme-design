"""Exercise budget-terminal process draining and late scientific harvest."""

from __future__ import annotations
import json
from pathlib import Path
from typing import Any
import pytest
from nyl12_covalent.design_queue_drain import drain_snapshot, require_idle_gpus


def test_budget_terminal_waits_submitted_process_then_harvests_late_result(
    tmp_path: Path,
) -> None:
    status = tmp_path / "process.json"
    endpoint = tmp_path / "endpoint.json"
    score = tmp_path / "score.json"
    plan = {
        "cases": [
            {
                "case_id": "one",
                "stages": {
                    name: {
                        "process_status": str(status),
                        "receipt": str(endpoint if name == "endpoint_qc" else score),
                    }
                    for name in ["canonicalization", "amber", "ipsae2", "endpoint_qc"]
                },
            }
        ]
    }
    state = {
        "status": "budget_exhausted",
        "cases": {"one": {"amber": {"status": "submitted"}}},
    }
    assert drain_snapshot(plan, state)["ready_for_GPU_guard"] is False
    status.write_text(json.dumps({"exit_status": None}))
    assert drain_snapshot(plan, state)["ready_for_GPU_guard"] is False
    status.write_text(json.dumps({"exit_status": 0}))
    endpoint.write_text(
        json.dumps(
            {
                "force_converged": True,
                "chemical_after_accepted": True,
                "endpoint_assembly_accepted": True,
            }
        )
    )
    score.write_text(json.dumps({"status": "completed"}))
    result = drain_snapshot(plan, state)
    assert result["ready_for_GPU_guard"] is True
    assert result["endpoint_harvest"][0]["late_relative_to_controller"] is True
    assert result["endpoint_harvest"][0]["native_score_sha256"]


def test_actual_guard_success_and_nonzero_rejection(
    tmp_path: Path, monkeypatch: pytest.MonkeyPatch
) -> None:
    import subprocess

    path = tmp_path / "runtime.json"
    path.write_text(
        json.dumps({"GPU-test": {"input_sha256": {}, "command": ["guard"]}})
    )

    def success(*args: Any, **kwargs: Any) -> subprocess.CompletedProcess[str]:
        return subprocess.CompletedProcess(
            args, 0, json.dumps({"accepted": True, "allocation_verified": True}), ""
        )

    monkeypatch.setattr(subprocess, "run", success)
    assert require_idle_gpus(path)[0]["allocation_verified"] is True

    def busy(*args: Any, **kwargs: Any) -> subprocess.CompletedProcess[str]:
        return subprocess.CompletedProcess(args, 1, "", "device holder remains")

    monkeypatch.setattr(subprocess, "run", busy)
    with pytest.raises(RuntimeError, match="GPU not drained"):
        require_idle_gpus(path)
