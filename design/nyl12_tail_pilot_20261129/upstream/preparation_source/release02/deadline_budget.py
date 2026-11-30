"""Absolute wall-clock gates and termination limited to owned MSA children."""

from __future__ import annotations

from datetime import datetime, timezone
import json
from pathlib import Path
import subprocess
from typing import Any


def remaining(deadline: str) -> float:
    """Return positive seconds before the explicit absolute UTC budget endpoint."""
    return max(
        0.0,
        (datetime.fromisoformat(deadline) - datetime.now(timezone.utc)).total_seconds(),
    )


def require_budget(deadline: str) -> float:
    """Reject every new network/process submission after its absolute deadline."""
    seconds = remaining(deadline)
    if seconds <= 0:
        raise TimeoutError("Absolute upstream preparation/prediction budget exhausted")
    return seconds


def write(path: Path, value: dict[str, Any]) -> None:
    """Publish one owned-process budget receipt atomically."""
    temporary = path.with_suffix(".publishing")
    temporary.write_text(json.dumps(value, indent=2) + "\n")
    temporary.replace(path)


def native_msa(
    argv: list[str],
    log: Any,
    env: dict[str, str],
    deadline: str,
    receipt_path: Path,
    request_hash: str,
) -> None:
    """Launch only before the deadline; terminate only this owned MSA child on expiry."""
    seconds = min(3600.0, require_budget(deadline))
    process = subprocess.Popen(argv, stdout=log, stderr=subprocess.STDOUT, env=env)
    receipt = dict(
        argv=argv,
        pid=process.pid,
        deadline=deadline,
        timeout_seconds=seconds,
        request_sha256=request_hash,
        status="running",
        started_utc=datetime.now(timezone.utc).isoformat(),
    )
    write(receipt_path, receipt)
    try:
        code = process.wait(timeout=min(seconds, require_budget(deadline)))
    except (subprocess.TimeoutExpired, TimeoutError) as exc:
        process.terminate()
        try:
            code = process.wait(timeout=10)
        except subprocess.TimeoutExpired:
            process.kill()
            code = process.wait(timeout=10)
        receipt.update(
            status="budget_expired",
            exit_status=code,
            ended_utc=datetime.now(timezone.utc).isoformat(),
            interrupted_request_preserved=True,
        )
        write(receipt_path, receipt)
        raise TimeoutError(
            "Owned native MSA child reached explicit budget; no resend"
        ) from exc
    receipt.update(
        status="completed" if code == 0 else "failed",
        exit_status=code,
        ended_utc=datetime.now(timezone.utc).isoformat(),
    )
    write(receipt_path, receipt)
    if code:
        raise subprocess.CalledProcessError(code, argv)
