"""Wait for exactly two WT terminal records and retain the progression decision."""

from __future__ import annotations

import argparse
import json
from pathlib import Path
import time

from wt_followthrough import decision, journal, validate_release, write


def collect(config_path: Path, timeout_seconds: float) -> dict:
    """Wait at bounded intervals without launching any further scientific work."""
    config = json.loads(config_path.read_text())
    validate_release(config)
    output = Path(config["output"])
    destination = output / "wt_progression_decision.json"
    if destination.exists():
        raise FileExistsError(destination)
    journal(
        config,
        "intent",
        "Wait for two WT processing terminal records",
        "No design launches",
    )
    deadline = time.monotonic() + timeout_seconds
    while time.monotonic() < deadline:
        failed = sorted(output.glob("worker_*_failed.json"))
        if failed:
            result = {
                "matched_design_followup_scientifically_eligible": False,
                "design_followup_launched": False,
                "reason": "WT followthrough failed explicitly",
                "failure_receipts": [str(path) for path in failed],
            }
            break
        completed = [output / f"worker_{seed}.json" for seed in config["seeds"]]
        if all(path.exists() for path in completed):
            rows = [json.loads(path.read_text())["result"] for path in completed]
            result = {**decision(rows), "WT_outcomes": rows}
            break
        time.sleep(30)
    else:
        raise TimeoutError("WT followthrough has no complete terminal census")
    write(destination, result)
    journal(config, "outcome", "WT progression decision", json.dumps(result))
    return result


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("config", type=Path)
    parser.add_argument("--timeout-hours", type=float, default=24)
    args = parser.parse_args()
    collect(args.config, args.timeout_hours * 3600)
