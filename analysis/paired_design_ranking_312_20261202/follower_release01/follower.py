"""Finite, single-CPU publisher of changed source-qualified paired rankings."""

from __future__ import annotations

import hashlib
import json
import logging
import os
import subprocess
import sys
import time
from datetime import UTC, datetime
from pathlib import Path

from run_cycle import HERE, run

DEADLINE = datetime.fromisoformat("2026-12-04T22:53:09.017689+00:00").timestamp()
ROOT = Path("/data/jpc/covalent-enzyme-design")


def atomic_json(path: Path, value: dict) -> None:
    """Atomically publish one native state object."""
    tmp = path.with_suffix(".tmp")
    tmp.write_text(json.dumps(value, indent=2) + "\n")
    os.replace(tmp, path)


def signature(snapshot: Path) -> str:
    """Identify immutable inspection source inputs without reranking unchanged polls."""
    meta = json.loads((snapshot / "inspection_authoritative.json").read_text())
    payload = json.dumps(meta["source_sha256"], sort_keys=True).encode()
    return hashlib.sha256(payload).hexdigest()


def publish_current(cycle: Path) -> None:
    """Expose only a fully qualified complete cycle with its curated manifest."""
    temporary = HERE / "current.next"
    temporary.symlink_to(cycle.relative_to(HERE), target_is_directory=True)
    os.replace(temporary, HERE / "current")


def journal(phase: str, action: str) -> None:
    """Record bounded watcher/cycle actions through the frozen journal writer."""
    subprocess.run(
        [
            sys.executable,
            str(HERE / "source/record_agent_action.py"),
            "--log",
            str(ROOT / "output_agent_actions/20261021.jsonl"),
            "--agent",
            "paired_ranking_312_follower01",
            "--phase",
            phase,
            "--action",
            action,
            "--permission-mode",
            "escalated",
            "--reason",
            "PI authorized finite single-CPU paired-ranking continuation until Dec4 22:53:09UTC",
            "--rollback",
            "Preserve all immutable cycles; original pinned audit and scientific jobs unchanged",
        ],
        check=True,
    )


def main() -> None:
    """Follow changed immutable inspection sources within the original deadline."""
    state_path = HERE / "state.json"
    state = {
        "process_state": "running",
        "deadline_utc": "2026-12-04T22:53:09.017689+00:00",
        "pid": os.getpid(),
        "cpu_affinity": sorted(os.sched_getaffinity(0)),
        "nice": os.getpriority(os.PRIO_PROCESS, 0),
        "science_jobs_launched": False,
        "matched_MD": "explicitly_deferred",
        "latest_complete_cycle": None,
        "source_signature": None,
    }
    atomic_json(state_path, state)
    journal(
        "intent",
        "Finite follower started; fixed312 sequence identities, pinned source closure, one nice15 CPU; check inspection/current every300s and rerank only changed qualified source identities; no MD/ML/jobs",
    )
    while time.time() < DEADLINE:
        snapshot = (
            ROOT / "analysis/nyl12_design_inspection312_20261202/current"
        ).resolve(strict=True)
        observed = signature(snapshot)
        if observed != state["source_signature"]:
            cycle = (
                HERE
                / "cycles"
                / datetime.now(UTC).strftime("checkpoint_%Y%m%dT%H%M%SZ")
            )
            journal(
                "intent",
                f"Rank new qualified inspection {snapshot}; output {cycle}; exact frozen command/inputs/manifests retained",
            )
            counts = run(snapshot, cycle, HERE / "retained_input_cache")
            publish_current(cycle)
            state.update(
                source_signature=observed,
                latest_complete_cycle=str(cycle),
                snapshot=str(snapshot),
                counts=counts,
                scientific_acceptance="structural_triage_only; activity_and_maturation_unmeasured",
                last_complete_utc=datetime.now(UTC).isoformat(),
            )
            atomic_json(state_path, state)
            journal(
                "outcome",
                f"Cycle qualified/published {cycle}; counts={json.dumps(counts, sort_keys=True)}; source/protection/physics/nativeCIF-PAE hashes passed; matched MD deferred",
            )
        state["last_checked_utc"] = datetime.now(UTC).isoformat()
        atomic_json(state_path, state)
        time.sleep(min(300, max(0, DEADLINE - time.time())))
    state["process_state"] = "deadline_reached"
    atomic_json(state_path, state)
    journal(
        "outcome",
        "Original campaign deadline reached; follower ended; latest complete current preserved; no science jobs changed",
    )


if __name__ == "__main__":
    logging.basicConfig(level=logging.INFO)
    try:
        main()
    except Exception as error:
        state_path = HERE / "state.json"
        state = json.loads(state_path.read_text()) if state_path.exists() else {}
        state.update(
            process_state="failed",
            error=f"{type(error).__name__}: {error}",
            failed_utc=datetime.now(UTC).isoformat(),
        )
        atomic_json(state_path, state)
        journal(
            "outcome",
            f"Follower failed explicitly; previous current preserved: {type(error).__name__}: {error}",
        )
        raise
