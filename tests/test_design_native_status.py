"""Native status preserves process, chemical and geometric distinctions."""

import json
from pathlib import Path
import subprocess

import pytest

from nyl12_covalent.design_native_status import (
    COMPARISON_GATES,
    summarize_native_release,
)


def _write(path: Path, payload: object) -> Path:
    path.parent.mkdir(parents=True, exist_ok=True)
    path.write_text(json.dumps(payload))
    return path


def _inputs(tmp_path: Path) -> tuple[Path, Path]:
    cases = []
    for name in ("WT", "accepted", "negative", "running", "queued"):
        cases.append(
            {
                "candidate": name,
                **{
                    key: str(tmp_path / name / f"{key}.json")
                    for key in ("native_prediction", "assessment", "dispatch_process")
                },
            }
        )
    for index, accepted in ((1, True), (2, False)):
        case = cases[index]
        _write(
            Path(case["native_prediction"]),
            {"exit_status": 0, "status": "prediction_completed"},
        )
        _write(Path(case["assessment"]), {"physically_accepted": accepted})
        _write(Path(case["dispatch_process"]), {"exit_status": 0 if accepted else 1})
    _write(
        Path(cases[3]["native_prediction"]), {"status": "running"}
    )
    _write(tmp_path / "run/status.json", {"status": "running"})
    _write(
        tmp_path / "comparison.json",
        {**dict.fromkeys(COMPARISON_GATES, True), "tier_AB_sites": 0},
    )
    release = _write(
        tmp_path / "release.json",
        {
            "cases": cases,
            "run": str(tmp_path / "run"),
            "expansion_gate": str(tmp_path / "comparison.json"),
            "prediction_cutoff": "2026-12-01T08:43:45+00:00",
            "overall_cutoff": "2026-12-01T14:43:45+00:00",
        },
    )
    job = _write(
        tmp_path / "job.json", {"session_name": "exact_owned_job", "exit_status": None}
    )
    return release, job


def test_native_counts_zero_hit_gate_and_actual_controller_health(
    tmp_path: Path, monkeypatch: pytest.MonkeyPatch
) -> None:
    release, job = _inputs(tmp_path)
    calls = []

    def tmux(argv: list[str], **kwargs: object) -> subprocess.CompletedProcess:
        calls.append(argv)
        return subprocess.CompletedProcess(argv, 0)

    monkeypatch.setattr("nyl12_covalent.design_native_status.subprocess.run", tmux)
    result = summarize_native_release(release, job)
    assert result["new_native_cases"] == {
        "expected": 4,
        "started": 3,
        "completed": 2,
        "physically_accepted": 1,
        "physically_rejected": 1,
        "running_receipts": 1,
        "dispatch_nonzero": 1,
        "unstarted": 1,
    }
    assert result["canary_comparison_complete"] is True
    assert result["controller_tmux_alive"] is True
    assert result["controller_process_unresolved"] is False
    assert result["adopted_WT_cases"] == 1
    assert calls == [["tmux", "has-session", "-t", "=exact_owned_job"]]


def test_dead_controller_and_missing_gates_are_explicit(
    tmp_path: Path, monkeypatch: pytest.MonkeyPatch
) -> None:
    release, job = _inputs(tmp_path)
    (tmp_path / "comparison.json").unlink()
    _write(tmp_path / "run/terminal.json", {"status": "queue_completed"})
    monkeypatch.setattr(
        "nyl12_covalent.design_native_status.subprocess.run",
        lambda *args, **kwargs: subprocess.CompletedProcess(args, 1),
    )
    result = summarize_native_release(release, job)
    assert result["controller_process_unresolved"] is True
    assert result["canary_comparison_complete"] is False
    assert result["controller_terminal"]["status"] == "queue_completed"


@pytest.mark.parametrize("invalid", ["tmux", "json", "acceptance"])
def test_invalid_evidence_fails_explicitly(
    tmp_path: Path, monkeypatch: pytest.MonkeyPatch, invalid: str
) -> None:
    release, job = _inputs(tmp_path)
    monkeypatch.setattr(
        "nyl12_covalent.design_native_status.subprocess.run",
        lambda *args, **kwargs: subprocess.CompletedProcess(
            args, 2 if invalid == "tmux" else 0, stderr="failed"
        ),
    )
    if invalid == "json":
        _write(tmp_path / "accepted/assessment.json", [])
    if invalid == "acceptance":
        _write(tmp_path / "accepted/assessment.json", {"physically_accepted": 1})
    with pytest.raises((ValueError, RuntimeError)):
        summarize_native_release(release, job)
