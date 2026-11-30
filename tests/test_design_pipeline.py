"""Exercise finite pipeline progression with real receipts and subprocess I/O."""

from __future__ import annotations

import json
import sys
from pathlib import Path
from typing import Any

import pytest

from nyl12_covalent import design_pipeline as pipeline
from nyl12_covalent.design_pipeline_manifest import (
    STAGES,
    digest,
    inspect_receipt,
    validate_plan,
)


def write(path: Path, value: Any) -> None:
    path.write_text(json.dumps(value))


def fixture(root: Path) -> tuple[Path, dict[str, Any]]:
    pinned = root / "approved_source.txt"
    pinned.write_text("immutable qualified adapter")
    artifact = root / "artifact.txt"
    artifact.write_text("scientific artifact")
    journal = root / "journal.py"
    journal.write_text("import sys\nassert '--phase' in sys.argv\n")
    pins = {str(pinned): digest(pinned)}
    stages = {}
    for name in STAGES:
        receipt = root / f"{name}.json"
        checks: dict[str, Any] = {"status": "completed"}
        if name == "native_qc":
            checks["accepted"] = True
        if name == "selection":
            checks.update(approved=True, case_ids=["WT_seed_1"])
        write(
            receipt,
            {**checks, "artifact": {"path": str(artifact), "sha256": digest(artifact)}},
        )
        stages[name] = {
            "receipt": str(receipt),
            "checks": checks,
            "status_field": "status",
            "pending_values": ["running"],
            "input_sha256": pins,
            "artifact_fields": ["artifact"],
        }
    plan = {
        "schema_version": 1,
        "approved_for_execution": True,
        "target_phi_sign": 1,
        "md_authorized": False,
        "authorized_case_ids": ["WT_seed_1"],
        "max_cases": 1,
        "max_seconds": 600,
        "input_sha256": pins,
        "journal_command": [sys.executable, str(journal)],
        "permission_mode": "sandbox",
        "cases": [{"case_id": "WT_seed_1", "stages": stages}],
    }
    path = root / "plan.json"
    write(path, plan)
    return path, plan


def test_adopts_complete_chain_without_omitting_any_stage(tmp_path: Path) -> None:
    """Every native artifact is hashed, adopted and retained in native JSON state."""
    path, _ = fixture(tmp_path)
    output = tmp_path / "orchestration"
    result = pipeline.run_once(path, output)
    assert result["status"] == "completed"
    assert result["process_completed"] is True
    assert tuple(result["cases"]["WT_seed_1"]) == STAGES
    assert all(
        row["status"] == "completed" for row in result["cases"]["WT_seed_1"].values()
    )
    assert json.loads((output / "state.json").read_text()) == result
    assert pipeline.run_once(path, output)["status"] == "completed"


def test_launches_real_lightweight_adapter_then_automatically_continues(
    tmp_path: Path,
) -> None:
    """Actual subprocess adapters write receipts and all downstream stages run."""
    path, plan = fixture(tmp_path)
    trace = tmp_path / "trace.jsonl"
    script = tmp_path / "adapter.py"
    script.write_text(
        "import json,sys\nfrom pathlib import Path\n"
        "name,source,target,trace=sys.argv[1:]\n"
        "data=json.loads(Path(source).read_text())\n"
        "assert Path(data['artifact']['path']).read_text()=='scientific artifact'\n"
        "Path(target).write_text(json.dumps(data))\n"
        "with Path(trace).open('a') as out: out.write(name+'\\n')\n"
    )
    for name, stage in plan["cases"][0]["stages"].items():
        receipt = Path(stage["receipt"])
        template = receipt.with_suffix(".template")
        receipt.rename(template)
        stage.update(
            command=[
                sys.executable,
                str(script),
                name,
                str(template),
                str(receipt),
                str(trace),
            ],
            cwd=str(tmp_path),
            timeout_seconds=10,
            execution_kind="tmux_launcher",
        )
    plan["cases"][0]["stages"]["metrics"]["terminal_case_manifest"] = str(
        tmp_path / "terminal_cases.json"
    )
    write(path, plan)
    assert pipeline.run_once(path, tmp_path / "run")["status"] == "completed"
    assert (
        json.loads((tmp_path / "terminal_cases.json").read_text())["cases"][0]["status"]
        == "completed"
    )
    assert trace.read_text().splitlines() == list(STAGES)


def test_failed_native_qc_blocks_amber_and_preserves_terminal_failure(
    tmp_path: Path,
) -> None:
    path, _ = fixture(tmp_path)
    native = tmp_path / "native_qc.json"
    data = json.loads(native.read_text())
    data["accepted"] = False
    write(native, data)
    state = pipeline.run_once(path, tmp_path / "run")["cases"]["WT_seed_1"]
    assert state["native_qc"]["status"] == "failed"
    assert state["amber"]["status"] == "blocked"
    data["accepted"] = True
    write(native, data)
    state = pipeline.run_once(path, tmp_path / "run")["cases"]["WT_seed_1"]
    assert state["native_qc"]["status"] == "failed"


def test_amber_failure_keeps_independent_native_confidence_scoring(
    tmp_path: Path,
) -> None:
    path, _ = fixture(tmp_path)
    (tmp_path / "amber.json").write_text('{"status":"failed"}')
    state = pipeline.run_once(path, tmp_path / "run")["cases"]["WT_seed_1"]
    assert state["amber"]["status"] == "failed"
    assert state["ipsae2"]["status"] == "completed"
    assert state["inspection"]["status"] == "completed"


def test_pending_job_is_not_submitted_twice(tmp_path: Path) -> None:
    path, plan = fixture(tmp_path)
    stage = plan["cases"][0]["stages"]["amber"]
    Path(stage["receipt"]).unlink()
    marker = tmp_path / "submitted"
    stage.update(
        command=[
            sys.executable,
            "-c",
            f"from pathlib import Path; Path({str(marker)!r}).touch()",
        ],
        cwd=str(tmp_path),
        timeout_seconds=10,
        execution_kind="tmux_launcher",
    )
    write(path, plan)
    assert pipeline.run_once(path, tmp_path / "run")["status"] == "waiting"
    assert marker.exists()
    marker.unlink()
    pipeline.run_once(path, tmp_path / "run")
    assert not marker.exists()


def test_rejects_changed_plan_and_expired_budget(tmp_path: Path) -> None:
    path, plan = fixture(tmp_path)
    pipeline.run_once(path, tmp_path / "run")
    plan["max_seconds"] += 1
    write(path, plan)
    with pytest.raises(ValueError, match="Plan changed"):
        pipeline.run_once(path, tmp_path / "run")
    state_path = tmp_path / "run2/state.json"
    pipeline.run_once(path, tmp_path / "run2")
    state = json.loads(state_path.read_text())
    state["started_unix"] = 0
    write(state_path, state)
    assert pipeline.run_once(path, tmp_path / "run2")["status"] == "budget_exhausted"


@pytest.mark.parametrize(
    "mutation,match",
    [
        (lambda p: p.update(approved_for_execution=False), "approval"),
        (lambda p: p.update(target_phi_sign=-1), "Positive"),
        (lambda p: p.update(authorized_case_ids=["extra"]), "finite"),
        (lambda p: p.update(cases=[]), "Unique"),
        (lambda p: p.update(input_sha256={}), "Pinned"),
        (lambda p: p["cases"][0]["stages"].pop("metrics"), "all stages"),
        (
            lambda p: p["cases"][0]["stages"]["native_qc"]["checks"].update(
                accepted=False
            ),
            "accepted",
        ),
        (
            lambda p: p["cases"][0]["stages"]["selection"]["checks"].update(
                approved=False
            ),
            "Selection",
        ),
    ],
)
def test_strict_plan_constraints(tmp_path: Path, mutation: Any, match: str) -> None:
    _, plan = fixture(tmp_path)
    mutation(plan)
    with pytest.raises(ValueError, match=match):
        validate_plan(plan)


def test_pins_receipts_artifacts_and_status(tmp_path: Path) -> None:
    _, plan = fixture(tmp_path)
    stage = plan["cases"][0]["stages"]["metrics"]
    stage["receipt_sha256"] = "0" * 64
    with pytest.raises(ValueError, match="Receipt hash"):
        inspect_receipt(stage)
    stage.pop("receipt_sha256")
    (tmp_path / "artifact.txt").write_text("changed")
    with pytest.raises(ValueError, match="Hash mismatch"):
        inspect_receipt(stage)


def test_journal_failure_prevents_stage_mutations(tmp_path: Path) -> None:
    path, plan = fixture(tmp_path)
    plan["journal_command"] = [sys.executable, "-c", "raise SystemExit(1)"]
    write(path, plan)
    with pytest.raises(pipeline.subprocess.CalledProcessError):
        pipeline.run_once(path, tmp_path / "run")
    assert not (tmp_path / "run").exists()


def test_watch_bounds_and_completes(tmp_path: Path) -> None:
    path, _ = fixture(tmp_path)
    with pytest.raises(ValueError, match="interval"):
        pipeline.watch(path, tmp_path / "run", 0)
    assert pipeline.watch(path, tmp_path / "run", 1)["status"] == "completed"


def test_zero_geometry_passing_models_still_complete_report(tmp_path: Path) -> None:
    """Tier and force outcomes are results, never process-completion prerequisites."""
    path, plan = fixture(tmp_path)
    for name in ["endpoint_qc", "metrics", "inspection"]:
        receipt = Path(plan["cases"][0]["stages"][name]["receipt"])
        value = json.loads(receipt.read_text())
        value.update(
            force_converged=False,
            tier_A_count=0,
            tier_B_count=0,
            chemical_after_accepted=False,
        )
        write(receipt, value)
    assert pipeline.run_once(path, tmp_path / "run")["status"] == "completed"


def test_failure_inclusive_metrics_and_cohort_barrier(tmp_path: Path) -> None:
    path, plan = fixture(tmp_path)
    stage = plan["cases"][0]["stages"]["metrics"]
    stage["cohort_terminal_before"] = ["endpoint_qc", "ipsae2"]
    stage["checks"] = {}
    stage["allowed_checks"] = {"status": ["completed", "completed_with_failures"]}
    value = json.loads(Path(stage["receipt"]).read_text())
    value["status"] = "completed_with_failures"
    write(Path(stage["receipt"]), value)
    write(path, plan)
    assert pipeline.run_once(path, tmp_path / "run")["status"] == "completed"


def test_submits_real_tmux_adapter_envelope(
    tmp_path: Path,
    monkeypatch: pytest.MonkeyPatch,
) -> None:
    """Only the external tmux launch is substituted; manifests and artifacts are real."""
    path, plan = fixture(tmp_path)
    stage = plan["cases"][0]["stages"]["amber"]
    Path(stage["receipt"]).unlink()
    stage.update(
        command=[sys.executable, "-c", "pass"],
        cwd=str(tmp_path),
        timeout_seconds=30,
        execution_kind="tmux_launcher",
        tmux={
            "session": "approved_amber",
            "output": str(tmp_path / "job"),
            "environment": {"CUDA_VISIBLE_DEVICES": "GPU-test"},
        },
    )
    launched = []

    def launch(*args: Any, **kwargs: Any) -> Path:
        launched.append((args, kwargs))
        return tmp_path / "job/run.sh"

    monkeypatch.setattr(pipeline, "launch_job", launch)
    write(path, plan)
    pipeline.run_once(path, tmp_path / "run")
    assert len(launched) == 1
    assert launched[0][1]["env_overrides"]["CUDA_VISIBLE_DEVICES"] == "GPU-test"
    assert launched[0][1]["input_paths"]
    pipeline.run_once(path, tmp_path / "run")
    assert len(launched) == 1


def test_failed_tmux_worker_becomes_terminal_instead_of_waiting_forever(
    tmp_path: Path,
) -> None:
    path, plan = fixture(tmp_path)
    stage = plan["cases"][0]["stages"]["amber"]
    Path(stage["receipt"]).unlink()
    process = tmp_path / "worker_status.json"
    write(process, {"exit_status": 1})
    stage["process_status"] = str(process)
    write(path, plan)
    result = pipeline.run_once(path, tmp_path / "run")
    assert result["status"] == "completed_with_failures"
    assert result["cases"]["WT_seed_1"]["amber"]["status"] == "failed"
    assert result["cases"]["WT_seed_1"]["inspection"]["status"] == "completed"


def test_preparation_receipt_waits_for_minimization(tmp_path: Path) -> None:
    """A completed topology receipt is not a terminal minimization result."""
    path, plan = fixture(tmp_path)
    stage = plan["cases"][0]["stages"]["amber"]
    stage["checks"]["stage"] = "minimization"
    stage["pending_matches"] = [
        {"status": "completed", "stage": "topology_preparation"}
    ]
    write(path, plan)
    receipt = Path(stage["receipt"])
    evidence = json.loads(receipt.read_text())
    for status, phase, expected in [
        ("completed", "topology_preparation", "pending_external"),
        ("running", "minimization", "pending_external"),
        ("completed", "minimization", "completed"),
    ]:
        write(receipt, {**evidence, "status": status, "stage": phase})
        result = pipeline.run_once(path, tmp_path / "run")
        assert result["cases"]["WT_seed_1"]["amber"]["status"] == expected
    assert result["status"] == "completed"


@pytest.mark.parametrize(
    ("status", "phase"),
    [
        ("completed", "unknown_stage"),
        ("failed", "topology_preparation"),
        ("failed", "minimization"),
    ],
)
def test_preparation_pending_rule_keeps_failure_gates(
    tmp_path: Path, status: str, phase: str
) -> None:
    """Only the explicitly declared successful earlier phase may wait."""
    _, plan = fixture(tmp_path)
    stage = plan["cases"][0]["stages"]["amber"]
    stage["checks"]["stage"] = "minimization"
    stage["pending_matches"] = [
        {"status": "completed", "stage": "topology_preparation"}
    ]
    path = Path(stage["receipt"])
    value = json.loads(path.read_text())
    write(path, {**value, "status": status, "stage": phase})
    with pytest.raises(ValueError, match="gate failed"):
        inspect_receipt(stage)


def test_failed_shared_collector_terminates_receipt_aliases(tmp_path: Path) -> None:
    """A failed collector terminates every consumer of its absent receipt."""
    path, plan = fixture(tmp_path)
    process = tmp_path / "collector_status.json"
    write(process, {"exit_status": 1})
    for name in ("metrics", "inspection"):
        stage = plan["cases"][0]["stages"][name]
        stage["process_status"] = str(process)
        Path(stage["receipt"]).unlink()
    write(path, plan)
    result = pipeline.run_once(path, tmp_path / "run")
    assert result["status"] == "completed_with_failures"
    for name in ("metrics", "inspection"):
        stage = result["cases"]["WT_seed_1"][name]
        assert stage["status"] == "failed"
        assert "Stage process exited 1" in stage["error"]


def test_expired_budget_publishes_report_despite_pending_external(
    tmp_path: Path,
) -> None:
    """A pending native receipt cannot suppress a finite cutoff report."""
    path, plan = fixture(tmp_path)
    Path(plan["cases"][0]["stages"]["prediction"]["receipt"]).unlink()
    output = tmp_path / "run"
    assert pipeline.run_once(path, output)["status"] == "waiting"
    state_path = output / "state.json"
    state = json.loads(state_path.read_text())
    state["started_unix"] = 0
    write(state_path, state)
    result = pipeline.run_once(path, output)
    assert result["status"] == "budget_exhausted"
    stages = result["cases"]["WT_seed_1"]
    assert stages["prediction"]["reason"] == "cutoff_skipped"
    assert stages["metrics"]["status"] == "completed"
    assert stages["inspection"]["status"] == "completed"


def test_accepted_stage_revalidation_does_not_rewrite_unchanged_state(
    tmp_path: Path,
    monkeypatch: pytest.MonkeyPatch,
) -> None:
    """Completed receipts remain checked without eleven full-state serializations."""
    path, _ = fixture(tmp_path)
    output = tmp_path / "run"
    pipeline.run_once(path, output)
    publications = []
    original = pipeline._publish

    def record(path: Path, state: dict[str, Any]) -> None:
        publications.append(path)
        original(path, state)

    monkeypatch.setattr(pipeline, "_publish", record)
    assert pipeline.run_once(path, output)["status"] == "completed"
    assert len(publications) == 1
    (tmp_path / "artifact.txt").write_text("changed")
    assert pipeline.run_once(path, output)["status"] == "completed_with_failures"
