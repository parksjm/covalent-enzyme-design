"""Verify finite overnight scheduling uses explicit control and resource gates."""

from __future__ import annotations

import copy
from pathlib import Path
from typing import Any

import pytest

from nyl12_covalent import design_pipeline as pipeline
from test_design_pipeline import fixture, write


def two_cases(tmp_path: Path) -> tuple[Path, dict[str, Any]]:
    """Provide two authorized cases with shared completed upstream evidence."""
    path, plan = fixture(tmp_path)
    design = copy.deepcopy(plan["cases"][0])
    design["case_id"] = "tail_01_seed_1"
    plan["cases"].append(design)
    names = [row["case_id"] for row in plan["cases"]]
    plan.update(authorized_case_ids=names, max_cases=2)
    for case in plan["cases"]:
        case["stages"]["selection"]["checks"]["case_ids"] = names
    receipt = tmp_path / "selection.json"
    import json

    value = json.loads(receipt.read_text())
    value["case_ids"] = names
    write(receipt, value)
    return path, plan


def command_stage(
    stage: dict[str, Any], receipt: Path, resource: str = "host:GPU-a"
) -> None:
    """Declare a bounded synthetic adapter without launching native engines."""
    stage.update(
        receipt=str(receipt),
        command=["/bin/true"],
        cwd=str(receipt.parent),
        timeout_seconds=5,
        execution_kind="tmux_launcher",
        resource_key=resource,
    )


def test_prediction_deadline_quarantines_case_and_continues_reporting(
    tmp_path: Path,
) -> None:
    """A cutoff stops new inference, blocks Amber and produces a terminal report."""
    path, plan = fixture(tmp_path)
    stage = plan["cases"][0]["stages"]["prediction"]
    Path(stage["receipt"]).unlink()
    command_stage(stage, Path(stage["receipt"]))
    stage["launch_deadline_unix"] = 1
    write(path, plan)
    result = pipeline.run_once(path, tmp_path / "run")
    case = result["cases"]["WT_seed_1"]
    assert result["status"] == "completed_with_failures"
    assert case["prediction"]["status"] == "failed"
    assert case["amber"]["status"] == "blocked"
    assert case["metrics"]["status"] == "completed"


def test_control_qc_gates_design_and_preserves_failure(tmp_path: Path) -> None:
    """Failed WT native chemistry blocks matched design inference before launch."""
    path, plan = two_cases(tmp_path)
    design = plan["cases"][1]["stages"]["prediction"]
    design["requires_case_stages"] = [{"case_id": "WT_seed_1", "stage": "native_qc"}]
    write(tmp_path / "native_qc.json", {"status": "completed", "accepted": False})
    write(path, plan)
    result = pipeline.run_once(path, tmp_path / "run")
    assert result["cases"]["tail_01_seed_1"]["prediction"]["status"] == "blocked"


def test_resource_exclusion_spans_prediction_and_amber(
    tmp_path: Path, monkeypatch: pytest.MonkeyPatch
) -> None:
    """A pending Amber process owns its GPU against another case's inference."""
    path, plan = two_cases(tmp_path)
    wt = plan["cases"][0]["stages"]
    design = plan["cases"][1]["stages"]
    command_stage(wt["amber"], tmp_path / "future_amber.json")
    command_stage(design["prediction"], tmp_path / "future_prediction.json")
    monkeypatch.setattr(pipeline, "_launch", lambda *args: {"command": ["synthetic"]})
    write(path, plan)
    result = pipeline.run_once(path, tmp_path / "run")
    assert result["cases"]["WT_seed_1"]["amber"]["status"] == "submitted"
    assert (
        result["cases"]["tail_01_seed_1"]["prediction"]["status"] == "pending_resource"
    )


def test_unknown_paired_control_is_rejected(tmp_path: Path) -> None:
    """Misspelled paired-control identities cannot silently leave a cohort waiting."""
    path, plan = fixture(tmp_path)
    plan["cases"][0]["stages"]["prediction"]["requires_case_stages"] = [
        {"case_id": "unknown", "stage": "native_qc"}
    ]
    write(path, plan)
    with pytest.raises(ValueError, match="paired-control"):
        pipeline.run_once(path, tmp_path / "run")


def test_finish_deadline_clamps_actual_child_timeout(tmp_path: Path) -> None:
    """A late launch receives only the remaining authorized process time."""
    import time

    stage = dict(
        command=["/usr/bin/timeout", "--kill-after=30s", "600s", "/bin/true"],
        cwd=str(tmp_path),
        timeout_seconds=5,
        finish_deadline_unix=time.time() + 5,
    )
    result = pipeline._launch(stage, tmp_path / "job")
    assert 0 < int(result["command"][2][:-1]) <= 5
    stage["finish_deadline_unix"] = 1
    with pytest.raises(TimeoutError):
        pipeline._launch(stage, tmp_path / "expired")
    assert not (tmp_path / "expired").exists()
