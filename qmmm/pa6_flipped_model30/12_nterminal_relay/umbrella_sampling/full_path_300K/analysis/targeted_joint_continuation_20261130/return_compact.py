"""Return finite compact relay evidence without signalling any remote process."""

from __future__ import annotations

import json
from pathlib import Path
import subprocess
import time

BASE = Path(__file__).resolve().parent
ROOT = Path("/data/jpc/covalent-enzyme-design")


def journal(phase: str, action: str) -> None:
    """Require the active journal append before dependent read-return work."""
    subprocess.run(
        [
            "python3",
            str(ROOT / "scripts/record_agent_action.py"),
            "--log",
            str(ROOT / "output_agent_actions/20261021.jsonl"),
            "--agent",
            "relay_compact_return_20261130",
            "--phase",
            phase,
            "--action",
            action,
            "--permission-mode",
            "escalated",
            "--reason",
            "Authorized deterministic18history relay evidence return",
            "--rollback",
            "Preserve remote outputs and all local returned evidence",
        ],
        check=True,
    )


def main() -> None:
    """Mirror compact declared-release artifacts every300seconds for at most48h."""
    target = BASE / "returned"
    target.mkdir(exist_ok=False)
    command = [
        "rsync",
        "-a",
        "--prune-empty-dirs",
        "--include=*/",
        "--include=*.json",
        "--include=*.jsonl",
        "--include=*.csv",
        "--include=*.npz",
        "--include=*.sha256",
        "--exclude=*",
        f"azalea:{BASE}/",
        str(target) + "/",
    ]
    started = time.monotonic()
    while time.monotonic() - started < 48 * 3600:
        journal("intent", "Read-only compactreturn batch: " + json.dumps(command))
        result = subprocess.run(command, capture_output=True, text=True, timeout=240)
        with (target / "return_transport.jsonl").open("a") as stream:
            stream.write(
                json.dumps(
                    dict(
                        command=command,
                        returncode=result.returncode,
                        stdout=result.stdout,
                        stderr=result.stderr,
                    )
                )
                + "\n"
            )
        journal(
            "outcome",
            f"Compactreturn exit={result.returncode}; stdout={result.stdout}; stderr={result.stderr}; remoteactions retained inreturned/actions.jsonl",
        )
        result.check_returncode()
        statuses = [
            json.loads((target / d / "status.json").read_text())
            for d in ["native_job_attempt02", "collector_job_attempt02"]
        ]
        if all(s["exit_status"] is not None for s in statuses):
            (target / "return_acceptance.json").write_text(
                json.dumps(
                    dict(
                        completed=True,
                        native_and_collector_exit=[s["exit_status"] for s in statuses],
                        sampling_converged=False,
                    ),
                    indent=2,
                )
                + "\n"
            )
            return
        time.sleep(300)
    raise TimeoutError("Compact return48h finite budget reached")


if __name__ == "__main__":
    main()
