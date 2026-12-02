"""Retain bounded routine scheduler actions without repeated journal scans."""

from datetime import datetime, timezone
import fcntl
import hashlib
import json
import os
from pathlib import Path
from typing import Any, Callable

Journal = Callable[[dict[str, Any], str, str], None]


class JournalFailure(BaseException):
    """Abort the scheduler across its ordinary scientific-failure isolation."""


def committed(main: Journal, plan: dict[str, Any], phase: str, action: str) -> None:
    """Abort dependent mutations if the mandatory main journal fails."""
    try:
        main(plan, phase, action)
    except Exception as error:
        raise JournalFailure(f"Main journal failed: {error}") from error


class SweepJournal:
    """Retain every routine action with one independently committed batch gate."""

    def __init__(self, plan: dict[str, Any], path: Path, main: Journal) -> None:
        """Set the plan, unique append-only trace and original journal callback."""
        self.plan = plan
        self.path = path
        self.main = main
        self.records = 0
        self.plan_hash = hashlib.sha256(
            json.dumps(plan, sort_keys=True).encode()
        ).hexdigest()

    def __enter__(self) -> "SweepJournal":
        """Commit intent before creating or writing any dependent trace."""
        committed(
            self.main, self.plan, "intent", f"Bounded scheduler sweep trace={self.path}"
        )
        self.path.parent.mkdir(parents=True, exist_ok=True)
        with self.path.open("x") as stream:
            stream.flush()
            os.fsync(stream.fileno())
        return self

    def record(self, plan: dict[str, Any], phase: str, action: str) -> None:
        """Append and sync one exact action before dependent work proceeds."""
        record = {
            "timestamp_utc": datetime.now(timezone.utc).isoformat(),
            "agent": "balanced144_source04",
            "phase": phase,
            "action": action,
            "permission_mode": plan["permission_mode"],
            "reason": "Authorized finite scheduler sweep; unchanged science",
            "affected_hashes": {"declared_plan_content_sha256": self.plan_hash},
            "rollback": "Preserve trace; resume original frozen scheduler plan",
        }
        try:
            with self.path.open("a") as stream:
                fcntl.flock(stream.fileno(), fcntl.LOCK_EX)
                stream.write(json.dumps(record, sort_keys=True) + "\n")
                stream.flush()
                os.fsync(stream.fileno())
        except Exception as error:
            raise JournalFailure(f"Action trace failed: {error}") from error
        self.records += 1

    def __exit__(self, kind: Any, error: Any, traceback: Any) -> None:
        """Commit the exact trace digest and failure after the bounded batch."""
        try:
            digest = hashlib.sha256(self.path.read_bytes()).hexdigest()
        except OSError as trace_error:
            committed(
                self.main,
                self.plan,
                "outcome",
                f"Sweep trace failed path={self.path}; error={trace_error!r}; "
                f"dependent work stopped; original_failure={error!r}",
            )
            raise JournalFailure(f"Action trace failed: {trace_error}") from trace_error
        committed(
            self.main,
            self.plan,
            "outcome",
            f"Bounded scheduler sweep trace={self.path}; sha256={digest}; "
            f"records={self.records}; failure={error!r}",
        )


def launch_with_journal(
    plan: dict[str, Any],
    stage: dict[str, Any],
    work: Path,
    launch: Callable[[dict[str, Any], Path], dict[str, Any]],
    main: Journal,
) -> dict[str, Any]:
    """Keep every actual stage launch behind separate main-journal gates."""
    action = f"Independent stage launch work={work}; command={stage['command']!r}"
    committed(main, plan, "intent", action)
    try:
        result = launch(stage, work)
    except BaseException as error:
        committed(main, plan, "outcome", f"{action}; failure={error!r}")
        raise
    committed(main, plan, "outcome", f"{action}; submitted={result!r}")
    return result
