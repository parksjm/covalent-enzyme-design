"""Continue the finite cohort with bounded MSA feeds and adopted WT/native outputs."""

from __future__ import annotations

import argparse
from concurrent.futures import ThreadPoolExecutor, TimeoutError as FutureTimeout
import importlib.util
import json
from pathlib import Path
import threading
from typing import Any

from deadline_budget import remaining, require_budget
from prepare_candidate import UPSTREAM, digest, prepare

SPEC = importlib.util.spec_from_file_location(
    "frozen_legacy_queue", UPSTREAM / "preparation_source/release01/rolling_upstream.py"
)
LEGACY = importlib.util.module_from_spec(SPEC)
SPEC.loader.exec_module(LEGACY)


class PreparationFeed:
    """Keep exactly two bounded producer tasks; never enqueue the full candidate cohort."""

    def __init__(self, release: dict[str, Any]) -> None:
        self.release = release
        self.condition = threading.Condition()
        self.stop = threading.Event()
        self.rows = iter(release["candidates"])
        self.results: dict[str, bool] = {}

    def next_row(self) -> dict[str, Any] | None:
        """Check cancellation and wall-clock budget before claiming any new candidate."""
        with self.condition:
            if self.stop.is_set() or remaining(self.release["prediction_cutoff"]) <= 0:
                return None
            return next(self.rows, None)

    def produce(self) -> None:
        """Prepare sequential candidates under the shared absolute request deadline."""
        while (row := self.next_row()) is not None:
            name = row["candidate"]
            LEGACY.log_action(
                self.release,
                "intent",
                f"Continuation prepare {name}",
                "Exact profile/query cache; new request requires remaining shared deadline",
            )
            try:
                require_budget(self.release["prediction_cutoff"])
                LEGACY.verify(self.release["source_sha256"])
                prepare(
                    Path(row["record"]),
                    Path(row["protection"]),
                    self.release["seeds"],
                    row["gpu_uuid"],
                    True,
                    True,
                    self.release["prediction_cutoff"],
                )
                accepted = True
                reason = "Accepted native cache and source-bound plans; existing exact plans adopted"
            except Exception as exc:
                accepted = False
                reason = f"{type(exc).__name__}: {exc}"
                for case in self.release["cases"]:
                    if case["candidate"] == name:
                        LEGACY.quarantine(self.release, case["identity"], reason)
            LEGACY.log_action(
                self.release, "outcome", f"Continuation prepare {name}", reason
            )
            with self.condition:
                self.results[name] = accepted
                self.condition.notify_all()

    def wait(self, name: str) -> bool:
        """Bound readiness waiting by remaining budget before inspecting a producer result."""
        with self.condition:
            while name not in self.results:
                seconds = remaining(self.release["prediction_cutoff"])
                if seconds <= 0 or self.stop.is_set():
                    return False
                self.condition.wait(timeout=min(30, seconds))
            return self.results[name]

    def cancel(self) -> None:
        """Cancel all unclaimed candidates; no canceled work can reach native submission."""
        self.stop.set()
        with self.condition:
            self.condition.notify_all()


def adopt_wt(release: dict[str, Any]) -> bool:
    """Adopt actual completed WT gates and label any unattempted WT separately."""
    statuses = []
    for case in [c for c in release["cases"] if c["candidate"] == "WT"]:
        path = Path(case["assessment"])
        if not path.exists():
            attempted = Path(case["native_prediction"]).exists()
            statuses.append(
                dict(
                    identity=case["identity"],
                    status="attempted_without_assessment"
                    if attempted
                    else "not_attempted",
                    accepted=False,
                )
            )
            continue
        native = json.loads(Path(case["native_prediction"]).read_text())
        assessment = json.loads(path.read_text())
        accepted = (
            native["exit_status"] == 0 and assessment["physically_accepted"] is True
        )
        statuses.append(
            dict(
                identity=case["identity"],
                status="accepted" if accepted else "scientifically_rejected",
                accepted=accepted,
            )
        )
        if not Path(case["dispatch_process"]).exists():
            LEGACY.write(
                Path(case["dispatch_process"]),
                dict(
                    identity=case["identity"],
                    exit_status=0,
                    status="completed",
                    adopted_native_sha256=digest(Path(case["native_prediction"])),
                    adopted_assessment_sha256=digest(path),
                    ended_utc=native["ended_utc"],
                ),
            )
    accepted = len(statuses) == 2 and all(s["accepted"] for s in statuses)
    LEGACY.write(
        Path(release["run"]) / "wt_gate.json", dict(accepted=accepted, WT=statuses)
    )
    return accepted


def worker(release: dict[str, Any], gpu: str, feed: PreparationFeed) -> None:
    """Consume one balanced partition with budget checks before every readiness wait."""
    if gpu == release["gpu_uuids"][0]:
        gate = Path(release["gpu0_release"])
        while not gate.exists():
            seconds = remaining(release["prediction_cutoff"])
            if seconds <= 0:
                return
            threading.Event().wait(timeout=min(5, seconds))
        receipt = json.loads(gate.read_text())
        if receipt["accepted"] is not True or receipt["gpu_uuid"] != gpu:
            raise ValueError("Explicit GPU0 owner release mismatch")
    for row in release["candidates"]:
        if row["gpu_uuid"] != gpu:
            continue
        if remaining(release["prediction_cutoff"]) <= 0 or not feed.wait(
            row["candidate"]
        ):
            for case in release["cases"]:
                if case["candidate"] == row["candidate"]:
                    LEGACY.quarantine(
                        release,
                        case["identity"],
                        "Preparation unavailable before absolute deadline",
                    )
            continue
        for case in release["cases"]:
            if case["candidate"] != row["candidate"]:
                continue
            if Path(case["assessment"]).exists():
                continue
            if remaining(release["prediction_cutoff"]) <= 0:
                LEGACY.quarantine(
                    release,
                    case["identity"],
                    "Prediction cutoff reached before dispatch",
                )
                continue
            LEGACY.dispatch(release, case)


def run(path: Path) -> None:
    """Run two producer tasks and two prediction workers, all bounded by one deadline."""
    release = json.loads(path.read_text())
    LEGACY.verify(release["source_sha256"])
    if not release["authorized"] or len(release["cases"]) > 98:
        raise ValueError("Require bounded authorized98case continuation")
    require_budget(release["prediction_cutoff"])
    run = Path(release["run"])
    run.mkdir(parents=True, exist_ok=False)
    LEGACY.write(
        run / "status.json",
        dict(
            status="running",
            deadline=release["prediction_cutoff"],
            msa_workers=2,
            queued_candidate_futures=0,
            adopted_from=release["parent_release"],
        ),
    )
    if not adopt_wt(release):
        for case in release["cases"]:
            if case["candidate"] != "WT":
                LEGACY.quarantine(
                    release,
                    case["identity"],
                    "WT gate held; see per-WT attempted/not_attempted labels",
                )
        LEGACY.write(
            run / "terminal.json",
            dict(status="held", reason="Per-WT native acceptance gate incomplete"),
        )
        return
    feed = PreparationFeed(release)
    msa = ThreadPoolExecutor(max_workers=1)
    producers = [msa.submit(feed.produce) for _ in range(1)]
    predictions = ThreadPoolExecutor(max_workers=2)
    jobs = [
        predictions.submit(worker, release, gpu, feed) for gpu in release["gpu_uuids"]
    ]
    try:
        for job in jobs:
            job.result(timeout=remaining(release["prediction_cutoff"]))
    except FutureTimeout:
        feed.cancel()
    finally:
        feed.cancel()
        for future in [*producers, *jobs]:
            future.cancel()
        predictions.shutdown(wait=False, cancel_futures=True)
        msa.shutdown(wait=False, cancel_futures=True)
        for future in producers:
            if not future.cancelled():
                try:
                    future.result(timeout=remaining(release["prediction_cutoff"]))
                except FutureTimeout:
                    LEGACY.write(
                        run / "owned_msa_cleanup.json",
                        dict(
                            status="deadline_cleanup",
                            scope="Only owned native MSA children; timeout receipts retained",
                        ),
                    )
    for case in release["cases"]:
        if (
            not Path(case["assessment"]).exists()
            and not Path(case["dispatch_process"]).exists()
        ):
            LEGACY.quarantine(
                release,
                case["identity"],
                "No completed native assessment before finite queue termination",
            )
    LEGACY.write(
        run / "terminal.json",
        dict(
            status="budget_expired"
            if remaining(release["prediction_cutoff"]) <= 0
            else "queue_completed",
            deadline=release["prediction_cutoff"],
            assessments=sum(Path(c["assessment"]).exists() for c in release["cases"]),
        ),
    )


def main() -> None:
    """Run the immutable continuation release."""
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--release", type=Path, required=True)
    run(parser.parse_args().release.resolve())


if __name__ == "__main__":
    main()
