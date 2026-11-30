"""Advance an authorized finite cohort through existing validated design tools."""

from __future__ import annotations

import fcntl
import json
import logging
import os
import subprocess
import time
from pathlib import Path
from typing import Any

from .jobs import launch_job
from .design_pipeline_budget import (
    REPORT_STAGES,
    budget_report_status,
    close_budget,
)

from .design_pipeline_manifest import (
    DEPENDENCIES,
    STAGES,
    digest,
    inspect_receipt,
    read_json,
    validate_plan,
    write_terminal_case_manifest,
)

LOGGER = logging.getLogger(__name__)


def _journal(plan: dict[str, Any], phase: str, action: str) -> None:
    subprocess.run(
        [
            *plan["journal_command"],
            "--phase",
            phase,
            "--action",
            action,
            "--permission-mode",
            plan["permission_mode"],
            "--reason",
            "Advance exactly the authorized design cohort using frozen stage adapters",
            "--rollback",
            "Retain stage outputs and failures; stop only this orchestrator",
        ],
        check=True,
        capture_output=True,
        text=True,
    )


def _publish(path: Path, state: dict[str, Any]) -> None:
    temporary = path.with_suffix(".tmp")
    temporary.write_text(json.dumps(state, indent=2, allow_nan=False) + "\n")
    os.replace(temporary, path)


def _launch(stage: dict[str, Any], work: Path) -> dict[str, Any]:
    command = list(stage["command"])
    if "finish_deadline_unix" in stage:
        remaining = int(stage["finish_deadline_unix"] - time.time())
        if remaining <= 0:
            raise TimeoutError("Stage finish deadline exhausted before launch")
        if command[:2] != ["/usr/bin/timeout", "--kill-after=30s"]:
            raise ValueError("A finish deadline requires the explicit timeout wrapper")
        command[2] = f"{min(remaining, int(command[2].removesuffix('s')))}s"
    work.mkdir(parents=True, exist_ok=False)
    (work / "command.json").write_text(json.dumps(command, indent=2) + "\n")
    if "tmux" in stage:
        spec = stage["tmux"]
        script = launch_job(
            spec["session"],
            Path(spec["output"]),
            Path(stage["cwd"]),
            command,
            env_overrides=spec["environment"],
            input_paths=[Path(path) for path in stage["input_sha256"]],
        )
        return {"command": command, "tmux_script": str(script)}
    with (work / "process.log").open("x") as log:
        result = subprocess.run(
            command,
            cwd=stage["cwd"],
            check=False,
            stdout=log,
            stderr=subprocess.STDOUT,
            timeout=stage["timeout_seconds"],
        )
    if result.returncode:
        raise RuntimeError(f"Stage command exited {result.returncode}: {work}")
    return {"command": command, "returncode": result.returncode}


def _advance_case(
    plan: dict[str, Any],
    case: dict[str, Any],
    states: dict[str, Any],
    output: Path,
    state_path: Path,
    state: dict[str, Any],
) -> None:
    for name in STAGES:
        previous = states.get(name, {})
        budget_report = state.get("budget_exhausted", False) and name in REPORT_STAGES
        if state.get("budget_exhausted", False) and name not in REPORT_STAGES:
            continue
        if previous.get("status") in {"failed", "blocked"}:
            continue
        dependencies = DEPENDENCIES[name]
        failed = [
            dep
            for dep in dependencies
            if states.get(dep, {}).get("status") in {"failed", "blocked"}
        ]
        report_stage = name in {"metrics", "inspection"}
        if failed and not report_stage:
            states[name] = {"status": "blocked", "dependencies": failed}
            continue
        if not budget_report and any(
            (
                states.get(dep, {}).get("status")
                not in {"completed", "failed", "blocked"}
                if report_stage
                else states.get(dep, {}).get("status") != "completed"
            )
            for dep in dependencies
        ):
            states[name] = {"status": "pending_dependencies"}
            continue
        stage = case["stages"][name]
        paired = stage.get("requires_case_stages", [])
        paired_states = [
            state["cases"].get(gate["case_id"], {}).get(gate["stage"], {})
            for gate in paired
        ]
        if any(row.get("status") in {"failed", "blocked"} for row in paired_states):
            states[name] = {"status": "blocked", "paired_control": paired}
            continue
        if any(row.get("status") != "completed" for row in paired_states):
            states[name] = {"status": "pending_control", "paired_control": paired}
            continue
        if not budget_report and any(
            state["cases"].get(other["case_id"], {}).get(required, {}).get("status")
            not in {"completed", "failed", "blocked"}
            for other in plan["cases"]
            for required in stage.get("cohort_terminal_before", [])
        ):
            states[name] = {"status": "pending_cohort"}
            continue
        action = f"case={case['case_id']} stage={name} inspect/adopt/advance"
        # Logging is outside failure isolation: a logging failure aborts mutations.
        journaled = "command" in stage and previous.get("status") != "completed"
        unchanged = False
        if journaled:
            _journal(plan, "intent", action)
        try:
            receipt = inspect_receipt(stage)
            if "process_status" in stage and Path(stage["process_status"]).exists():
                process = read_json(stage["process_status"])
                code = process["exit_status"]
                if code is not None and (code != 0 or receipt is None):
                    raise RuntimeError(
                        f"Stage process exited {code}; required receipt={stage['receipt']}"
                    )
            if previous.get("status") == "completed":
                if receipt is None or (
                    receipt["receipt_sha256"] != previous["receipt_sha256"]
                    or receipt["artifacts"] != previous["artifacts"]
                ):
                    raise ValueError(
                        "Previously accepted receipt changed or disappeared"
                    )
                unchanged = True
                continue
            if receipt is not None:
                states[name] = {"status": "completed", **receipt}
            elif "command" not in stage or previous.get("status") == "submitted":
                states[name] = {
                    "status": "submitted" if "command" in stage else "pending_external",
                    "receipt": stage["receipt"],
                }
            else:
                if time.time() >= stage.get("launch_deadline_unix", float("inf")):
                    raise TimeoutError(
                        "New stage launches stopped at declared deadline"
                    )
                resource = stage.get("resource_key")
                busy = resource is not None and any(
                    (other["case_id"], other_name) != (case["case_id"], name)
                    and other_stage.get("resource_key") == resource
                    and state["cases"]
                    .get(other["case_id"], {})
                    .get(other_name, {})
                    .get("status")
                    == "submitted"
                    for other in plan["cases"]
                    for other_name, other_stage in other["stages"].items()
                )
                if busy:
                    states[name] = {"status": "pending_resource", "resource": resource}
                    continue
                states[name] = {"status": "submitted", "receipt": stage["receipt"]}
                _publish(state_path, state)  # Crash/restart cannot submit duplicates.
                if "terminal_case_manifest" in stage:
                    write_terminal_case_manifest(
                        plan, state, Path(stage["terminal_case_manifest"])
                    )
                execution = _launch(stage, output / case["case_id"] / name)
                receipt = inspect_receipt(stage)
                states[name] = (
                    {"status": "completed", **receipt, **execution}
                    if receipt
                    else {"status": "submitted", **execution}
                )
        except (
            OSError,
            ValueError,
            KeyError,
            RuntimeError,
            TimeoutError,
            subprocess.TimeoutExpired,
        ) as exc:
            if "command" in stage and not journaled:
                unchanged = True  # A logger failure must not publish mutations.
                _journal(plan, "intent", action)
                unchanged = False
            states[name] = {"status": "failed", "error": f"{type(exc).__name__}: {exc}"}
            LOGGER.error("%s: %s", action, exc)
        finally:
            if not unchanged:
                _publish(state_path, state)
            if "command" in stage and not unchanged:
                _journal(
                    plan,
                    "outcome",
                    f"{action}: status={states[name]['status']}; "
                    f"receipt={stage['receipt']}",
                )


def run_once(plan_path: Path, output: Path) -> dict[str, Any]:
    """Advance each ready stage once, adopting receipts without duplicate jobs.

    Args:
        plan_path: Frozen explicit plan with exact finite cohort and commands.
        output: Orchestration state/log directory; never a scientific run folder.

    Returns:
        Authoritative state containing independent per-stage acceptance records.
    """
    plan = read_json(plan_path)
    validate_plan(plan)
    _journal(plan, "intent", f"RUN finite pipeline {plan_path}; state={output}")
    output.mkdir(parents=True, exist_ok=True)
    with (output / "pipeline.lock").open("a") as lock:
        fcntl.flock(lock.fileno(), fcntl.LOCK_EX | fcntl.LOCK_NB)
        state_path = output / "state.json"
        identity = digest(plan_path)
        state = (
            read_json(state_path)
            if state_path.exists()
            else {
                "plan_sha256": identity,
                "started_unix": time.time(),
                "cases": {},
                "process_completed": False,
                "claim_of_improved_activity": False,
            }
        )
        if state["plan_sha256"] != identity:
            raise ValueError(
                "Plan changed; create a new explicitly authorized continuation"
            )
        if time.time() - state["started_unix"] > plan["max_seconds"]:
            close_budget(plan, state)
            for case in plan["cases"]:
                _advance_case(
                    plan,
                    case,
                    state["cases"][case["case_id"]],
                    output,
                    state_path,
                    state,
                )
            state["status"] = budget_report_status(state)
        else:
            for case in plan["cases"]:
                states = state["cases"].setdefault(case["case_id"], {})
                _advance_case(plan, case, states, output, state_path, state)
            statuses = [
                row["status"]
                for stages in state["cases"].values()
                for row in stages.values()
            ]
            terminal = all(
                value in {"completed", "failed", "blocked"} for value in statuses
            )
            state["process_completed"] = terminal
            state["status"] = (
                ("completed_with_failures" if "failed" in statuses else "completed")
                if terminal
                else "waiting"
            )
        state["observed_unix"] = time.time()
        _publish(state_path, state)
    _journal(
        plan,
        "outcome",
        f"RUN finite pipeline: {state['status']}; state={state_path}; "
        f"sha256={digest(state_path)}",
    )
    return state


def watch(
    plan_path: Path, output: Path, interval_seconds: float = 60
) -> dict[str, Any]:
    """Advance stages to terminal state within the plan's finite time budget."""
    if not 1 <= interval_seconds <= 60:
        raise ValueError("Watch interval must be between 1 and 60 seconds")
    while True:
        state = run_once(plan_path, output)
        if state["status"] not in {"waiting", "finalizing_budget"}:
            return state
        time.sleep(interval_seconds)
