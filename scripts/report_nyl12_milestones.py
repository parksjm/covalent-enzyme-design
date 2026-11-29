#!/usr/bin/env python3
"""Publish deterministic checkpoints; optionally notify only new decision events."""

from __future__ import annotations

import argparse
from datetime import datetime, timezone
import hashlib
import json
import logging
from pathlib import Path
import subprocess
import time

from nyl12_covalent.study_milestones import build_snapshot, render_markdown

LOGGER = logging.getLogger(__name__)


class NotificationError(RuntimeError):
    """Retain a failed/ambiguous notification without automatically retrying it."""


def _write(path: Path, record: dict) -> None:
    temporary = path.with_suffix(path.suffix + ".tmp")
    temporary.write_text(json.dumps(record, indent=2) + "\n")
    temporary.replace(path)


def _journal(plan: dict, phase: str, action: str) -> None:
    subprocess.run(
        [*plan["journal_command"], "--phase", phase, "--action", action],
        check=True,
        stdout=subprocess.DEVNULL,
    )


def _notify(plan: dict, event: dict, folder: Path) -> None:
    if (folder / "submission.json").exists():
        return
    if folder.exists():
        raise NotificationError(f"Reconcile retained notification intent: {folder}")
    folder.mkdir(parents=True, exist_ok=False)
    message = folder / "message.txt"
    message.write_text(
        event["message"] + "\n\nScientific acceptance requires PI review.\n"
    )
    command = [
        *plan["notification_command"],
        "--event",
        event["event"],
        "--run",
        str(folder),
        "--message-file",
        str(message),
    ]
    if event["event"] == "question":
        command.extend(["--question-id", event["id"]])
    _write(folder / "intent.json", {"event": event, "command": command})
    process = subprocess.run(command, cwd=plan["notification_cwd"], check=False)
    if process.returncode:
        _write(folder / "failure.json", {"exit_status": process.returncode})
        raise NotificationError(f"Notification CLI failed; inspect {folder}")
    _write(
        folder / "submission.json",
        {"native_cli_exit": 0, "inbox_delivery_confirmed": False},
    )


def _run(args: argparse.Namespace) -> None:
    raw = args.plan.read_bytes()
    identity = hashlib.sha256(raw).hexdigest()
    plan = json.loads(raw)
    if plan["poll_seconds"] < 60 or not 0 < plan["max_hours"] <= 336:
        raise ValueError("Require bounded watch and polling >=60 seconds")
    args.output.mkdir(parents=True, exist_ok=True)
    ledger = args.output / "event_state.json"
    previous = []
    if ledger.exists():
        saved = json.loads(ledger.read_text())
        if saved["plan_sha256"] != identity:
            raise ValueError("Changed plan requires a new versioned output directory")
        previous = saved["active_events"]
    if args.command == "watch" and not ledger.exists():
        raise ValueError("Prime the known baseline before starting a watch")
    deadline = time.monotonic() + plan["max_hours"] * 3600
    while True:
        _journal(plan, "intent", "Evaluate pinned milestone evidence " + identity)
        if hashlib.sha256(args.plan.read_bytes()).hexdigest() != identity:
            raise ValueError("Pinned milestone plan changed")
        for name, expected in plan["source_sha256"].items():
            if hashlib.sha256(Path(name).read_bytes()).hexdigest() != expected:
                raise ValueError("Pinned report source changed: " + name)
        snapshot = build_snapshot(plan, datetime.now(timezone.utc))
        _write(args.output / "latest.json", snapshot)
        (args.output / "latest.md").write_text(render_markdown(snapshot))
        active = [event["id"] for event in snapshot["events"]]
        if args.notify and args.command != "prime":
            for event in snapshot["events"]:
                if event["id"] not in previous:
                    event_identity = event["id"].replace(":", "_")
                    _notify(plan, event, args.output / "notifications" / event_identity)
        _write(ledger, {"active_events": active, "plan_sha256": identity})
        previous = active
        _journal(
            plan, "outcome", "Published checkpoint; native jobs unchanged; LLM calls0"
        )
        if args.command != "watch" or time.monotonic() >= deadline:
            return
        time.sleep(plan["poll_seconds"])


def main() -> None:
    """Evaluate a pinned plan once or watch with bounded, event-only alerts."""
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("command", choices=("prime", "once", "watch"))
    parser.add_argument("--plan", type=Path, required=True)
    parser.add_argument("--output", type=Path, required=True)
    parser.add_argument("--notify", action="store_true")
    args = parser.parse_args()
    logging.basicConfig(level=logging.INFO)
    try:
        _run(args)
    except Exception as error:
        args.output.mkdir(parents=True, exist_ok=True)
        _write(
            args.output / "error.json",
            {
                "error": f"{type(error).__name__}: {error}",
                "scientific_jobs_changed": False,
            },
        )
        if args.notify and not isinstance(error, NotificationError):
            plan = json.loads(args.plan.read_text())
            _notify(
                plan,
                {
                    "id": "supervisor_failure",
                    "event": "error",
                    "message": f"Milestone supervisor stopped: {error}",
                },
                args.output / "notifications/supervisor_failure",
            )
        raise


if __name__ == "__main__":
    main()
