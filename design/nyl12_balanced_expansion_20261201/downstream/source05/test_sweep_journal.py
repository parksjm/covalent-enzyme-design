"""Check routine trace durability and independent scientific launch gates."""

import hashlib
import json
from pathlib import Path
from typing import Any

import pytest

from sweep_journal import JournalFailure, SweepJournal, launch_with_journal


def test_retains_every_trace_record_and_commits_digest(tmp_path: Path) -> None:
    events = []
    plan = {"permission_mode": "escalated"}
    path = tmp_path / "trace.jsonl"
    with SweepJournal(plan, path, lambda *args: events.append(args)) as batch:
        batch.record(plan, "intent", "inspect first")
        batch.record(plan, "outcome", "first complete")
    rows = [json.loads(line) for line in path.read_text().splitlines()]
    assert [r["action"] for r in rows] == ["inspect first", "first complete"]
    assert all(r["affected_hashes"] and r["rollback"] for r in rows)
    assert len(events) == 2
    assert hashlib.sha256(path.read_bytes()).hexdigest() in events[-1][-1]


def test_main_journal_failure_blocks_launch(tmp_path: Path) -> None:
    launches = []

    def fail(*args: Any) -> None:
        raise OSError("journal unavailable")

    with pytest.raises(JournalFailure, match="unavailable"):
        launch_with_journal(
            {},
            {"command": ["engine"]},
            tmp_path,
            lambda *args: launches.append(args),
            fail,
        )
    assert launches == []


def test_trace_failure_stops_dependent_launch(tmp_path: Path) -> None:
    launches = []
    path = tmp_path / "trace.jsonl"
    with pytest.raises(JournalFailure):
        with SweepJournal(
            {"permission_mode": "escalated"}, path, lambda *args: None
        ) as batch:
            path.unlink()
            path.mkdir()
            batch.record(batch.plan, "intent", "next action")
            launches.append("must not launch")
    assert launches == []


def test_launch_gates_are_unbatched_and_failures_recorded(tmp_path: Path) -> None:
    events = []

    def main(*args: Any) -> None:
        events.append(args)

    stage = {"command": ["engine"]}
    assert launch_with_journal(
        {}, stage, tmp_path, lambda *args: {"submitted": True}, main
    ) == {"submitted": True}
    assert [r[1] for r in events] == ["intent", "outcome"]

    def fail(*args: Any) -> dict[str, Any]:
        raise RuntimeError("launch failed")

    with pytest.raises(RuntimeError, match="launch failed"):
        launch_with_journal({}, stage, tmp_path, fail, main)
    assert "failure=RuntimeError" in events[-1][-1]
