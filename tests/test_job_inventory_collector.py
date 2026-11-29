"""Fixture-only coverage for the retained inventory refresh collector."""

import importlib.util
import json
import os
from pathlib import Path
import subprocess

import pytest

SPEC = importlib.util.spec_from_file_location(
    "inventory_collector",
    Path(__file__).parents[1]
    / "provenance/job_inventory_20261128_evening_collector.py",
)
MOD = importlib.util.module_from_spec(SPEC)
SPEC.loader.exec_module(MOD)


def make_process(proc: Path, pid: int, name: str, state: str, cwd: Path) -> Path:
    """Create a process fixture with one thread."""
    path = proc / str(pid)
    path.mkdir(parents=True)
    (path / "comm").write_text(name)
    (path / "stat").write_text(f"{pid} ({name}) {state}")
    (path / "cwd").symlink_to(cwd)
    (path / "task").mkdir()
    (path / "task" / str(pid)).mkdir()
    return path


def test_process_races_and_filtering(
    tmp_path: Path, caplog: pytest.LogCaptureFixture
) -> None:
    """Keep valid entries while surfacing vanished or malformed process files."""
    root = tmp_path / "repo"
    root.mkdir()
    proc = tmp_path / "proc"
    make_process(proc, 1, "sander", "R", root)
    make_process(proc, 2, "sander", "Z", root)
    make_process(proc, 3, "bash", "S", root)
    make_process(proc, 4, "python", "S", tmp_path)
    (proc / "5").mkdir()
    result = MOD.collect_processes(root, proc)
    assert [p["pid"] for p in result["processes"]] == [1]
    assert result["process_errors"] and "failed" in caplog.text
    original = os.getuid()
    from unittest.mock import patch

    with patch.object(MOD.os, "getuid", return_value=original + 1):
        assert (
            MOD.collect_processes(root, proc)["external_aggregate"]["non_z_processes"]
            == 3
        )


def test_status_errors_and_selection(tmp_path: Path) -> None:
    """Malformed receipts must be reported instead of silently disappearing."""
    branch = tmp_path / MOD.BASE / "analysis"
    for directory, content in [
        ("boundary", "{"),
        ("latest106", "{}"),
        ("other", "{}"),
        ("source", "{}"),
    ]:
        path = branch / directory / "status.json"
        path.parent.mkdir(parents=True)
        path.write_text(content)
    result = MOD.collect_statuses(tmp_path)
    assert len(result["statuses"]) == 1
    assert len(result["status_errors"]) == 1


def test_command_and_main(
    monkeypatch: pytest.MonkeyPatch, capsys: pytest.CaptureFixture[str]
) -> None:
    """Surface command failures and emit the collected JSON without host inspection."""
    monkeypatch.setattr(
        MOD.subprocess,
        "run",
        lambda *a, **k: subprocess.CompletedProcess(a, 1, "", "failed"),
    )
    assert MOD.command_status(["fake"])["returncode"] == 1

    def missing(*args: object, **kwargs: object) -> None:
        raise FileNotFoundError("gone")

    monkeypatch.setattr(MOD.subprocess, "run", missing)
    assert MOD.command_status(["fake"])["error"] == "gone"
    monkeypatch.setattr(MOD, "collect_processes", lambda *a: {"processes": []})
    monkeypatch.setattr(MOD, "collect_statuses", lambda *a: {"statuses": []})
    MOD.main()
    assert json.loads(capsys.readouterr().out)["processes"] == []
