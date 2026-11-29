"""Verify milestone CLI transactions without notifications or native changes."""

from __future__ import annotations

import argparse
import hashlib
import importlib.util
import json
from pathlib import Path
import subprocess
import sys
from types import ModuleType, SimpleNamespace
from typing import Any
from unittest.mock import Mock

import pytest

CLI_PATH = Path(__file__).resolve().parents[1] / "scripts/report_nyl12_milestones.py"
SPEC = importlib.util.spec_from_file_location(
    "report_nyl12_milestones_under_test", CLI_PATH
)
assert SPEC is not None and SPEC.loader is not None
CLI = importlib.util.module_from_spec(SPEC)
sys.modules[SPEC.name] = CLI
SPEC.loader.exec_module(CLI)


@pytest.fixture
def cli(monkeypatch: pytest.MonkeyPatch) -> ModuleType:
    monkeypatch.setattr(
        CLI.subprocess, "run", Mock(return_value=SimpleNamespace(returncode=0))
    )
    monkeypatch.setattr(CLI, "_journal", Mock())
    return CLI


def _case(tmp_path: Path, count: int = 10, command: str = "once") -> argparse.Namespace:
    evidence = tmp_path / "native.json"
    evidence.write_text(json.dumps({"accepted": count}))
    source = tmp_path / "source.py"
    source.write_text("qualified source\n")
    plan = {
        "schema_version": 1,
        "poll_seconds": 60,
        "max_hours": 1,
        "source_sha256": {str(source): hashlib.sha256(source.read_bytes()).hexdigest()},
        "journal_command": ["mock-journal"],
        "notification_command": ["mock-notification", "--channel", "pi"],
        "notification_cwd": str(tmp_path),
        "observations": [],
        "milestones": [
            {
                "id": "relay",
                "path": str(evidence),
                "on_missing": "waiting",
                "fields": ["accepted"],
                "error_if": [],
                "complete_if": [{"key": "accepted", "operator": "ge", "value": 10}],
                "event": "question",
                "message": "Review checkpoint.",
            }
        ],
    }
    path = tmp_path / "plan.json"
    path.write_text(json.dumps(plan))
    return argparse.Namespace(
        plan=path, output=tmp_path / "report", command=command, notify=False
    )


def _plan(args: argparse.Namespace) -> dict[str, Any]:
    return json.loads(args.plan.read_text())


def _event(kind: str = "question") -> dict[str, str]:
    return {"id": "relay:complete", "event": kind, "message": "Review checkpoint."}


def test_atomic_write_replaces_document_without_temporary_residue(
    tmp_path: Path,
) -> None:
    path = tmp_path / "ledger.json"
    path.write_text('{"old": true}')
    CLI._write(path, {"new": [1, 2]})
    assert json.loads(path.read_text()) == {"new": [1, 2]}
    assert path.read_text().endswith("\n")
    assert not path.with_suffix(".json.tmp").exists()


@pytest.mark.parametrize("kind", ["question", "completed"])
def test_notification_command_and_submission_receipt(
    tmp_path: Path, cli: ModuleType, kind: str
) -> None:
    args = _case(tmp_path)
    folder = args.output / "notifications/relay_complete"
    event = _event(kind)
    cli._notify(_plan(args), event, folder)
    argv = [
        "mock-notification",
        "--channel",
        "pi",
        "--event",
        kind,
        "--run",
        str(folder),
        "--message-file",
        str(folder / "message.txt"),
    ]
    if kind == "question":
        argv += ["--question-id", "relay:complete"]
    cli.subprocess.run.assert_called_once_with(argv, cwd=str(tmp_path), check=False)
    assert json.loads((folder / "intent.json").read_text()) == {
        "event": event,
        "command": argv,
    }
    assert json.loads((folder / "submission.json").read_text()) == {
        "native_cli_exit": 0,
        "inbox_delivery_confirmed": False,
    }
    assert (
        "Scientific acceptance requires PI review."
        in (folder / "message.txt").read_text()
    )


def test_submitted_notification_is_not_sent_again(
    tmp_path: Path, cli: ModuleType
) -> None:
    args = _case(tmp_path)
    folder = args.output / "notifications/relay_complete"
    cli._notify(_plan(args), _event(), folder)
    first = (folder / "submission.json").read_bytes()
    cli._notify(_plan(args), _event(), folder)
    assert cli.subprocess.run.call_count == 1
    assert (folder / "submission.json").read_bytes() == first


def test_retained_intent_requires_reconciliation(
    tmp_path: Path, cli: ModuleType
) -> None:
    args = _case(tmp_path)
    folder = args.output / "notifications/relay_complete"
    folder.mkdir(parents=True)
    (folder / "intent.json").write_text('{"unconfirmed": true}')
    with pytest.raises(cli.NotificationError, match="Reconcile"):
        cli._notify(_plan(args), _event(), folder)
    cli.subprocess.run.assert_not_called()


def test_cli_failure_is_retained_and_cannot_be_automatically_retried(
    tmp_path: Path, cli: ModuleType
) -> None:
    args = _case(tmp_path)
    folder = args.output / "notifications/relay_complete"
    cli.subprocess.run.return_value = SimpleNamespace(returncode=7)
    with pytest.raises(cli.NotificationError, match="CLI failed"):
        cli._notify(_plan(args), _event(), folder)
    assert json.loads((folder / "failure.json").read_text()) == {"exit_status": 7}
    assert not (folder / "submission.json").exists()
    with pytest.raises(cli.NotificationError, match="Reconcile"):
        cli._notify(_plan(args), _event(), folder)
    assert cli.subprocess.run.call_count == 1


@pytest.mark.parametrize("command", ["prime", "once"])
def test_publish_readable_report_and_ledger_without_notifications_or_native_changes(
    tmp_path: Path, cli: ModuleType, command: str
) -> None:
    args = _case(tmp_path, command=command)
    native = tmp_path / "native.json"
    before = (native.read_bytes(), native.stat().st_mtime_ns)
    cli._run(args)
    snapshot = json.loads((args.output / "latest.json").read_text())
    assert snapshot["milestones"][0]["state"] == "complete"
    assert snapshot["scientific_jobs_changed"] is False
    assert snapshot["llm_calls"] == 0
    assert "| relay | complete |" in (args.output / "latest.md").read_text()
    ledger = json.loads((args.output / "event_state.json").read_text())
    assert ledger["active_events"] == ["relay:complete"]
    assert ledger["plan_sha256"] == hashlib.sha256(args.plan.read_bytes()).hexdigest()
    assert (native.read_bytes(), native.stat().st_mtime_ns) == before
    cli.subprocess.run.assert_not_called()
    assert cli._journal.call_count == 2


def test_prime_suppresses_notifications_even_when_requested(
    tmp_path: Path, cli: ModuleType
) -> None:
    args = _case(tmp_path, command="prime")
    args.notify = True
    cli._run(args)
    cli.subprocess.run.assert_not_called()


def test_run_stable_transaction_folder_prevents_duplicate_after_lost_ledger(
    tmp_path: Path, cli: ModuleType
) -> None:
    args = _case(tmp_path)
    args.notify = True
    cli._run(args)
    ledger = args.output / "event_state.json"
    saved = json.loads(ledger.read_text())
    saved["active_events"] = []
    ledger.write_text(json.dumps(saved))
    cli._run(args)
    cli._run(args)
    assert cli.subprocess.run.call_count == 1
    assert (args.output / "notifications/relay_complete/submission.json").is_file()


def test_watch_requires_primed_ledger(tmp_path: Path, cli: ModuleType) -> None:
    with pytest.raises(ValueError, match="Prime"):
        cli._run(_case(tmp_path, command="watch"))
    cli.subprocess.run.assert_not_called()


def test_watch_waits_and_publishes_new_event_without_native_commands(
    tmp_path: Path, cli: ModuleType, monkeypatch: pytest.MonkeyPatch
) -> None:
    args = _case(tmp_path, count=0, command="prime")
    cli._run(args)
    args.command, args.notify = "watch", True
    clock = iter([0, 0, 4000])
    monkeypatch.setattr(cli.time, "monotonic", lambda: next(clock))
    sleeper = Mock(
        side_effect=lambda _: (tmp_path / "native.json").write_text('{"accepted": 10}')
    )
    monkeypatch.setattr(cli.time, "sleep", sleeper)
    cli._run(args)
    sleeper.assert_called_once_with(60)
    assert cli.subprocess.run.call_count == 1
    assert (
        json.loads((args.output / "latest.json").read_text())["milestones"][0]["state"]
        == "complete"
    )


@pytest.mark.parametrize("poll, hours", [(59, 1), (60, 0), (60, 337)])
def test_unbounded_or_frequent_watch_is_rejected(
    tmp_path: Path, cli: ModuleType, poll: int, hours: int
) -> None:
    args = _case(tmp_path)
    plan = _plan(args)
    plan.update(poll_seconds=poll, max_hours=hours)
    args.plan.write_text(json.dumps(plan))
    with pytest.raises(ValueError, match="bounded watch"):
        cli._run(args)


def test_changed_plan_cannot_reuse_ledger(tmp_path: Path, cli: ModuleType) -> None:
    args = _case(tmp_path)
    cli._run(args)
    args.plan.write_text(args.plan.read_text() + "\n")
    with pytest.raises(ValueError, match="Changed plan"):
        cli._run(args)


def test_changed_plan_during_poll_fails(tmp_path: Path, cli: ModuleType) -> None:
    args = _case(tmp_path)
    cli._journal.side_effect = lambda *_: args.plan.write_text(
        args.plan.read_text() + "\n"
    )
    with pytest.raises(ValueError, match="Pinned milestone plan changed"):
        cli._run(args)


def test_changed_pinned_source_fails(tmp_path: Path, cli: ModuleType) -> None:
    args = _case(tmp_path)
    (tmp_path / "source.py").write_text("changed source\n")
    with pytest.raises(ValueError, match="Pinned report source changed"):
        cli._run(args)
    assert not (args.output / "latest.json").exists()


def _argv(args: argparse.Namespace) -> list[str]:
    return [
        "report_nyl12_milestones.py",
        args.command,
        "--plan",
        str(args.plan),
        "--output",
        str(args.output),
        *(["--notify"] if args.notify else []),
    ]


def test_main_records_and_notifies_supervisor_failure(
    tmp_path: Path, cli: ModuleType, monkeypatch: pytest.MonkeyPatch
) -> None:
    args = _case(tmp_path)
    args.notify = True
    (tmp_path / "source.py").write_text("changed source\n")
    monkeypatch.setattr(sys, "argv", _argv(args))
    with pytest.raises(ValueError, match="Pinned report source"):
        cli.main()
    error = json.loads((args.output / "error.json").read_text())
    assert error["scientific_jobs_changed"] is False
    assert "ValueError" in error["error"]
    assert (args.output / "notifications/supervisor_failure/submission.json").exists()
    assert cli.subprocess.run.call_count == 1


def test_main_notification_failure_does_not_trigger_second_notification(
    tmp_path: Path, cli: ModuleType, monkeypatch: pytest.MonkeyPatch
) -> None:
    args = _case(tmp_path)
    args.notify = True
    cli.subprocess.run.return_value = SimpleNamespace(returncode=9)
    monkeypatch.setattr(sys, "argv", _argv(args))
    with pytest.raises(cli.NotificationError):
        cli.main()
    assert (
        "NotificationError"
        in json.loads((args.output / "error.json").read_text())["error"]
    )
    assert not (args.output / "notifications/supervisor_failure").exists()
    assert not (args.output / "event_state.json").exists()
    assert cli.subprocess.run.call_count == 1


def test_journal_command_is_checked(tmp_path: Path, cli: ModuleType) -> None:
    plan = _plan(_case(tmp_path))
    original = SPEC.loader
    assert original is not None
    # A separate import retains the fixture's notification subprocess guard.
    journal = CLI._journal
    assert isinstance(journal, Mock)
    spec = importlib.util.spec_from_file_location("milestone_journal_check", CLI_PATH)
    assert spec is not None and spec.loader is not None
    module = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(module)
    module._journal(plan, "intent", "Read native checkpoint")
    cli.subprocess.run.assert_called_once_with(
        ["mock-journal", "--phase", "intent", "--action", "Read native checkpoint"],
        check=True,
        stdout=subprocess.DEVNULL,
    )
