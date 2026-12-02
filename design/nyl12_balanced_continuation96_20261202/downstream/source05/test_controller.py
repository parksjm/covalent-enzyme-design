"""Verify stable continuation entry points and explicit prerequisite failures."""

from pathlib import Path
from types import SimpleNamespace
from typing import Any
import json
import sys

import pytest

import controller
from sweep_journal import JournalFailure


def test_installed_sweep_keeps_launch_and_trace_gates(
    tmp_path: Path, monkeypatch: pytest.MonkeyPatch
) -> None:
    sys.path.insert(0, str(controller.ORIGINAL / "runtime/src"))
    from nyl12_covalent import design_pipeline

    events = []
    launches = []
    plan = {"permission_mode": "escalated"}
    path = tmp_path / "plan.json"
    path.write_text(json.dumps(plan))

    def original(plan_path: Path, output: Path) -> dict[str, Any]:
        design_pipeline._journal(plan, "intent", "routine inspect")
        design_pipeline._launch({"command": ["diagnostic only"]}, output)
        return {"status": "completed"}

    monkeypatch.setattr(design_pipeline, "run_once", original)
    monkeypatch.setattr(design_pipeline, "_journal", lambda *args: events.append(args))
    monkeypatch.setattr(design_pipeline, "_launch", lambda *args: {})
    pipeline = controller.install(
        launch_override=lambda *args: launches.append(args) or {"submitted": True}
    )
    assert pipeline.run_once(path, tmp_path)["status"] == "completed"
    assert len(launches) == 1
    assert [e[1] for e in events] == ["intent", "intent", "outcome", "outcome"]


def test_load_requires_existing_source(tmp_path: Path) -> None:
    path = tmp_path / "sample.py"
    path.write_text("VALUE = 7\n")
    assert controller.load(path, "source04_test_fixture").VALUE == 7
    with pytest.raises(FileNotFoundError):
        controller.load(tmp_path / "missing.py", "source04_missing_fixture")


def test_journal_failure_escapes_scheduler_failure_isolation(
    tmp_path: Path, monkeypatch: pytest.MonkeyPatch
) -> None:
    sys.path.insert(0, str(controller.ORIGINAL / "runtime/src"))
    from nyl12_covalent import design_pipeline

    mutations = []
    path = tmp_path / "plan.json"
    path.write_text(json.dumps({"permission_mode": "escalated"}))

    def original(plan_path: Path, output: Path) -> dict[str, Any]:
        try:
            design_pipeline._launch({"command": ["must not launch"]}, output)
        except (OSError, ValueError, KeyError, RuntimeError, TimeoutError):
            mutations.append("must not isolate logger failure")
        mutations.append("must not advance next stage")
        return {}

    def main(plan: dict[str, Any], phase: str, action: str) -> None:
        if action.startswith("Independent"):
            raise OSError("main journal unavailable")

    monkeypatch.setattr(design_pipeline, "run_once", original)
    monkeypatch.setattr(design_pipeline, "_journal", main)
    monkeypatch.setattr(design_pipeline, "_launch", lambda *args: {})
    pipeline = controller.install(
        launch_override=lambda *args: mutations.append("must not launch")
    )
    with pytest.raises(JournalFailure, match="unavailable"):
        pipeline.run_once(path, tmp_path)
    assert mutations == []


@pytest.mark.parametrize("accepted", [True, False])
def test_main_resumes_release_only(
    monkeypatch: pytest.MonkeyPatch, accepted: bool
) -> None:
    calls = []
    manifest = {
        "source_sha256": {},
        "overall_deadline_unix": 123,
        "baseline_directory": "/preserved/baseline",
    }

    def read(path: Path) -> dict[str, Any]:
        return (
            manifest
            if path.name == "launch_manifest03.json"
            else {"accepted": accepted}
        )

    fake = SimpleNamespace(
        read=read,
        run=lambda *args: calls.append(("run", args)),
        publish_combined=lambda *args: calls.append(("publish", args)),
    )
    monkeypatch.setattr(controller, "install", lambda: None)
    monkeypatch.setattr(controller, "load", lambda *args: fake)
    if accepted:
        controller.main()
        assert [r[0] for r in calls] == ["run", "publish"]
        assert calls[0][1][1:] == ("release01", 123)
    else:
        with pytest.raises(ValueError, match="canary"):
            controller.main()
        assert calls == []
