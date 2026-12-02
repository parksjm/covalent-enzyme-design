"""Run a finite, balanced, source-pinned upstream cohort with two native MSA feeds."""

from __future__ import annotations

import argparse
from concurrent.futures import ThreadPoolExecutor
from datetime import datetime, timezone
import json
import os
from pathlib import Path
import subprocess
import sys
import threading
import time
from typing import Any

from prepare_candidate import UPSTREAM, prepare

sys.path.insert(0, str(UPSTREAM / "release01/vendor"))
from campaign_common import verify, write  # noqa: E402

LOCK = threading.Lock()


def log_action(release: dict[str, Any], phase: str, action: str, result: str) -> None:
    """Journal every independently gated native preparation/dispatch operation."""
    subprocess.run(
        [
            sys.executable,
            str(Path(release["root"]) / "scripts/record_agent_action.py"),
            "--log",
            str(Path(release["root"]) / "output_agent_actions/20261021.jsonl"),
            "--agent",
            "overnight_upstream",
            "--phase",
            phase,
            "--action",
            action,
            "--permission-mode",
            "escalated",
            "--reason",
            result,
            "--rollback",
            "Preserve each source-bound attempt and quarantine; no automatic retry",
        ],
        check=True,
    )


def now() -> datetime:
    """Return the current timezone-aware UTC time."""
    return datetime.now(timezone.utc)


def quarantine(release: dict[str, Any], identity: str, reason: str) -> None:
    """Publish one explicit case/candidate failure while preserving all native evidence."""
    for case in release["cases"]:
        if case["identity"] == identity and not Path(case["dispatch_process"]).exists():
            write(
                Path(case["dispatch_process"]),
                dict(
                    identity=identity,
                    exit_status=1,
                    status="failed",
                    reason=reason,
                    ended_utc=now().isoformat(),
                ),
            )
    write(
        Path(release["run"]) / "quarantine" / f"{identity}.json",
        dict(
            identity=identity,
            status="quarantined",
            reason=reason,
            observed_utc=now().isoformat(),
        ),
    )


def case_command(release: dict[str, Any], case: dict[str, Any]) -> list[str]:
    """Construct a bounded invocation of the immutable per-case upstream runner."""
    remaining = int(
        (datetime.fromisoformat(release["prediction_cutoff"]) - now()).total_seconds()
    )
    if remaining <= 0:
        raise TimeoutError("Prediction cutoff reached")
    return [
        "/usr/bin/timeout",
        "--kill-after=30s",
        f"{min(10800, remaining)}s",
        release["project_python"],
        release["runner"],
        "--plan",
        case["plan"],
    ]


def dispatch(release: dict[str, Any], case: dict[str, Any]) -> bool:
    """Run one fresh prediction/QC case and preserve independent terminal process state."""
    identity = case["identity"]
    log_action(
        release,
        "intent",
        f"Dispatch {identity}",
        "Authorized bounded upstream native prediction and unchanged QC",
    )
    try:
        verify(release["source_sha256"])
        argv = case_command(release, case)
        work = Path(case["work"])
        work.mkdir(parents=True, exist_ok=True)
        write(
            work / "dispatch.command.json",
            dict(argv=argv, started_utc=now().isoformat()),
        )
        with (work / "dispatch.log").open("x") as handle:
            result = subprocess.run(
                argv,
                env={
                    **os.environ,
                    "PYTHONDONTWRITEBYTECODE": "1",
                    "OMP_NUM_THREADS": "1",
                    "OPENBLAS_NUM_THREADS": "1",
                    "MKL_NUM_THREADS": "1",
                    "NUMEXPR_NUM_THREADS": "1",
                },
                stdout=handle,
                stderr=subprocess.STDOUT,
                check=False,
            )
        write(
            Path(case["dispatch_process"]),
            dict(
                identity=identity,
                exit_status=result.returncode,
                ended_utc=now().isoformat(),
                status="completed" if result.returncode == 0 else "failed",
            ),
        )
        if result.returncode:
            raise RuntimeError(f"Native dispatch process exit {result.returncode}")
        assessment = json.loads(Path(case["assessment"]).read_text())
        log_action(
            release,
            "outcome",
            f"Dispatch {identity}",
            f"Native process0; physical_acceptance={assessment['physically_accepted']}",
        )
        return bool(assessment["physically_accepted"])
    except Exception as exc:
        quarantine(release, identity, f"{type(exc).__name__}: {exc}")
        log_action(
            release,
            "outcome",
            f"Dispatch {identity}",
            f"Quarantined {type(exc).__name__}: {exc}",
        )
        return False


def prefetch(release: dict[str, Any], row: dict[str, Any]) -> bool:
    """Prepare each candidate once with two independent seeds and shared query cache."""
    log_action(
        release,
        "intent",
        f"Prefetch {row['candidate']}",
        "Profile-qualified exact query/settings native MSA, maximum two concurrent",
    )
    try:
        verify(release["source_sha256"])
        prepare(
            Path(row["record"]),
            Path(row["protection"]),
            release["seeds"],
            row["gpu_uuid"],
            True,
            True,
        )
        log_action(
            release,
            "outcome",
            f"Prefetch {row['candidate']}",
            "Native MSA accepted and two source-bound independent plans ready",
        )
        return True
    except Exception as exc:
        quarantine(
            release, row["candidate"], f"MSA/preparation {type(exc).__name__}: {exc}"
        )
        for case in release["cases"]:
            if case["candidate"] == row["candidate"]:
                quarantine(
                    release,
                    case["identity"],
                    f"Candidate preparation failed: {type(exc).__name__}: {exc}",
                )
        log_action(
            release,
            "outcome",
            f"Prefetch {row['candidate']}",
            f"Quarantined {type(exc).__name__}: {exc}",
        )
        return False


def await_first_wt(release: dict[str, Any], case: dict[str, Any]) -> bool:
    """Observe the already authorized running first WT without launching it twice."""
    while now() < datetime.fromisoformat(release["prediction_cutoff"]):
        assessment = Path(case["assessment"])
        if assessment.exists():
            return bool(json.loads(assessment.read_text())["physically_accepted"])
        status = json.loads(Path(release["first_wt_job_status"]).read_text())
        if status["exit_status"] is not None:
            quarantine(
                release,
                case["identity"],
                f"First WT exited without native assessment: {status['exit_status']}",
            )
            return False
        time.sleep(30)
    return False


def wait_gpu0(release: dict[str, Any]) -> None:
    """Wait for the independent generation/crossscore owner to release GPU0 explicitly."""
    path = Path(release["gpu0_release"])
    while now() < datetime.fromisoformat(release["prediction_cutoff"]):
        if path.exists():
            receipt = json.loads(path.read_text())
            if (
                receipt["accepted"] is not True
                or receipt["gpu_uuid"] != release["gpu_uuids"][0]
            ):
                raise ValueError("GPU0 owner release identity mismatch")
            return
        time.sleep(30)
    raise TimeoutError("GPU0 owner release missed prediction cutoff")


def worker(release: dict[str, Any], gpu: str, futures: dict[str, Any]) -> None:
    """Consume one bounded GPU partition in predeclared balanced stratum order."""
    if gpu == release["gpu_uuids"][0]:
        wait_gpu0(release)
    for row in release["candidates"]:
        if row["gpu_uuid"] != gpu:
            continue
        if not futures[row["candidate"]].result():
            continue
        for case in release["cases"]:
            if case["candidate"] != row["candidate"]:
                continue
            if now() >= datetime.fromisoformat(release["prediction_cutoff"]):
                quarantine(
                    release,
                    case["identity"],
                    "Prediction cutoff reached before dispatch",
                )
                continue
            dispatch(release, case)


def run(path: Path) -> None:
    """Prefetch the approved cohort and require both fresh WT native gates before designs."""
    release = json.loads(path.read_text())
    verify(release["source_sha256"])
    if (
        not release["authorized"]
        or len(release["cases"]) > 98
        or len(release["seeds"]) != 2
    ):
        raise ValueError("Explicit bounded98-case release required")
    run = Path(release["run"])
    run.mkdir(parents=True, exist_ok=False)
    write(
        run / "status.json",
        dict(status="running", started_utc=now().isoformat(), max_models=98),
    )
    with ThreadPoolExecutor(max_workers=2) as msa:
        futures = {
            row["candidate"]: msa.submit(prefetch, release, row)
            for row in release["candidates"]
        }
        wt = [case for case in release["cases"] if case["candidate"] == "WT"]
        wt_ok = await_first_wt(release, wt[0])
        if wt_ok:
            wt_ok = dispatch(release, wt[1])
        if not wt_ok:
            for case in release["cases"]:
                if case["candidate"] != "WT":
                    quarantine(
                        release,
                        case["identity"],
                        "Both first fresh WT native QC gates required",
                    )
            write(
                run / "terminal.json",
                dict(
                    status="held",
                    reason="Fresh WT native gate failed",
                    observed_utc=now().isoformat(),
                ),
            )
            for future in futures.values():
                future.cancel()
            return
        write(
            run / "wt_gate.json",
            dict(
                accepted=True,
                identities=[c["identity"] for c in wt],
                observed_utc=now().isoformat(),
            ),
        )
        with ThreadPoolExecutor(max_workers=2) as predictions:
            jobs = [
                predictions.submit(worker, release, gpu, futures)
                for gpu in release["gpu_uuids"]
            ]
            for job in jobs:
                job.result()
    write(
        run / "terminal.json",
        dict(
            status="queue_completed",
            observed_utc=now().isoformat(),
            assessments=sum(Path(c["assessment"]).exists() for c in release["cases"]),
            quarantined=len(list((run / "quarantine").glob("*.json"))),
        ),
    )


def main() -> None:
    """Run one immutable authorized upstream release in persistent tmux."""
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--release", type=Path, required=True)
    run(parser.parse_args().release.resolve())


if __name__ == "__main__":
    main()
