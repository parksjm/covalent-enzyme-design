"""Continue failed native scoring with original receipts; retain all Amber work."""

from __future__ import annotations

import argparse
import copy
import fcntl
import json
import os
from pathlib import Path
import re
import signal
import subprocess
import sys
import time
from typing import Any

ROOT = next(
    p for p in Path(__file__).resolve().parents if (p / "pyproject.toml").exists()
)
sys.path.insert(0, str(ROOT / "src"))
from nyl12_covalent.design_pipeline_manifest import digest, read_json, validate_plan  # noqa: E402


def write(path: Path, value: Any) -> None:
    """Create an immutable continuation artifact."""
    path.parent.mkdir(parents=True, exist_ok=True)
    with path.open("x") as handle:
        json.dump(value, handle, indent=2, allow_nan=False)
        handle.write("\n")


def corrected_plan(
    parent: dict[str, Any], upstream: dict[str, Any], output: Path
) -> dict[str, Any]:
    """Change only native scoring receipt/job identities and terminal report handoff."""
    plan = copy.deepcopy(parent)
    native = {row["identity"]: row["native_prediction"] for row in upstream["cases"]}
    if set(native) != set(plan["authorized_case_ids"]):
        raise ValueError("Continuation must preserve exactly the finite native cohort")
    for case in plan["cases"]:
        name = case["case_id"]
        stage = case["stages"]["ipsae2"]
        position = stage["command"].index("--native-receipt") + 1
        stage["command"][position] = native[name]
        stage["tmux"]["session"] += "_score03"
        stage["tmux"]["output"] = str(output / "jobs" / name / "ipsae2")
        stage["process_status"] = str(output / "jobs" / name / "ipsae2/status.json")
        metrics = case["stages"]["metrics"]
        if "terminal_case_manifest" in metrics:
            target = str(output / "terminal_case_manifest.json")
            metrics["terminal_case_manifest"] = target
            position = metrics["command"].index("--terminal-case-manifest") + 1
            metrics["command"][position] = target
    return plan


def continue_scoring(parent: Path, upstream_path: Path, output: Path) -> Path:
    """Prepare a new plan and hand off its coordinator at a held pipeline lock.

    Args:
        parent: Running release directory with immutable plan and native state.
        upstream_path: Same authorized upstream cohort, with original native receipts.
        output: New continuation directory; parent artifacts remain unchanged.

    Returns:
        Validated continuation plan path. No engine is restarted or stopped.
    """
    output.mkdir(parents=True, exist_ok=False)
    plan = corrected_plan(
        read_json(parent / "plan.json"), read_json(upstream_path), output
    )
    validate_plan(plan)
    write(output / "plan.json", plan)
    with (parent / "state/pipeline.lock").open("a") as lock:
        limit = time.monotonic() + 120
        while True:
            try:
                fcntl.flock(lock, fcntl.LOCK_EX | fcntl.LOCK_NB)
                break
            except BlockingIOError:
                if time.monotonic() >= limit:
                    raise TimeoutError(
                        "Parent coordinator did not reach a safe handoff"
                    )
                time.sleep(1)
        parent_plan = str(parent / "plan.json")
        pattern = (
            re.escape(str(parent / "source/scripts/run_design_pipeline.py"))
            + " WATCH --plan "
            + re.escape(parent_plan)
        )
        found = subprocess.run(
            ["pgrep", "-f", pattern], capture_output=True, text=True, check=True
        )
        pids = [int(value) for value in found.stdout.split()]
        if len(pids) != 1:
            raise ValueError(f"Expected exactly one parent coordinator: {pids}")
        pid = pids[0]
        argv = Path(f"/proc/{pid}/cmdline").read_bytes().decode().split("\x00")
        if "WATCH" not in argv or parent_plan not in argv:
            raise ValueError("Coordinator process identity differs")
        state = read_json(parent / "state/state.json")
        if any(
            stages.get("ipsae2", {}).get("status") == "completed"
            for stages in state["cases"].values()
        ):
            raise ValueError(
                "Unexpected completed parent scoring requires explicit review"
            )
        write(output / "adopted_parent_state.json", state)
        os.kill(pid, signal.SIGTERM)
        for stages in state["cases"].values():
            prior = stages.get("ipsae2", {})
            stages["ipsae2"] = {
                "status": "pending_dependencies",
                "parent_attempt": prior,
            }
            for name in ("metrics", "inspection"):
                stages[name] = {"status": "pending_dependencies"}
        state["plan_sha256"] = digest(output / "plan.json")
        state["process_completed"] = False
        state["status"] = "waiting"
        state["continuation"] = {
            "parent_plan": parent_plan,
            "parent_state_sha256": digest(output / "adopted_parent_state.json"),
            "reason": "Native scoring uses original upstream receipt, not Amber identity adapter",
        }
        write(output / "state/state.json", state)
        write(
            output / "handoff.json",
            {
                "terminated_coordinator_pid": pid,
                "adopted_Amber_unchanged": True,
                "new_plan_sha256": state["plan_sha256"],
                "upstream_sha256": digest(upstream_path),
            },
        )
    return output / "plan.json"


def main() -> None:
    """Prepare exactly the explicit prospective scoring continuation."""
    parser = argparse.ArgumentParser(description=__doc__)
    for name in ("parent", "upstream", "output"):
        parser.add_argument(f"--{name}", required=True, type=Path)
    args = parser.parse_args()
    continue_scoring(
        args.parent.resolve(), args.upstream.resolve(), args.output.resolve()
    )


if __name__ == "__main__":
    main()
