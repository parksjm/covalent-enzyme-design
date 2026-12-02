"""Adopt qualified native heating without repeating it or editing pinned workers."""

from __future__ import annotations

from datetime import datetime, timezone
import json
import os
from pathlib import Path
import shutil
import signal
import time
from typing import Any

import numpy as np

from .deacylation_hydration import digest, write_json
from .hydration_pair_gates import validate_stage
from .hydration_pair_native import journal, verify_release


def process_state(pid: int, proc_root: Path = Path("/proc")) -> dict:
    """Read Linux process identity, lifetime and unreaped native exit status."""
    entry = proc_root / str(pid)
    fields = (entry / "stat").read_text().split(") ", 1)[1].split()
    return dict(
        pid=pid,
        state=fields[0],
        parent_pid=int(fields[1]),
        start_ticks=fields[19],
        wait_status=int(fields[49]),
        command=(entry / "cmdline").read_bytes().replace(b"\0", b" ").decode(),
    )


def verify_held_controller(record: dict, source: Path) -> dict:
    """Verify exact PID lifetime and command before any owned-controller signal."""
    current = process_state(record["controller_pid"])
    if (
        current["start_ticks"] != record["controller_start_ticks"]
        or current["state"] not in {"T", "t"}
        or str(source) not in current["command"]
        or str(source.parent / "run_hydration_product_pair.py")
        not in current["command"]
    ):
        raise ValueError("Held controller identity/state changed; no signal sent")
    return current


def wait_for_heating(record: dict, source: Path, deadline: float) -> dict:
    """Keep the native heater running until its verified zombie records exit zero."""
    while time.monotonic() < deadline:
        verify_held_controller(record, source)
        native = process_state(record["native_pid"])
        if native["start_ticks"] != record["native_start_ticks"]:
            raise ValueError("Native PID lifetime changed")
        if native["state"] == "Z":
            code = os.waitstatus_to_exitcode(native["wait_status"])
            if code != 0:
                raise ValueError(f"Inherited native heating exit {code}")
            return native | {"exit_code": code}
        if native["state"] in {"T", "t", "X"}:
            raise ValueError("Native heating stopped unexpectedly")
        time.sleep(min(30, max(0, deadline - time.monotonic())))
    raise TimeoutError("Authorized campaign deadline expired while heating")


def retire_controller(root: Path, source: Path, record: dict, native: dict) -> None:
    """Retire only the held owner after its child has exited and been accepted."""
    verify_held_controller(record, source)
    current = process_state(record["native_pid"])
    if (
        current["state"] != "Z"
        or current["start_ticks"] != native["start_ticks"]
        or os.waitstatus_to_exitcode(current["wait_status"]) != 0
    ):
        raise ValueError("Cannot retire a controller with an unaccepted/live child")
    journal(
        root,
        "intent",
        f"Retire verified held controller {record['controller_pid']} after native heat exit0; SIGTERM then SIGCONT; no native signal",
    )
    descriptor = os.pidfd_open(record["controller_pid"], 0)
    continued = False
    try:
        verify_held_controller(record, source)
        signal.pidfd_send_signal(descriptor, signal.SIGTERM)
        try:
            signal.pidfd_send_signal(descriptor, signal.SIGCONT)
            continued = True
        except ProcessLookupError:
            journal(
                root,
                "outcome",
                "Owned controller exited on SIGTERM; PID-bound SIGCONT no longer needed",
            )
    finally:
        os.close(descriptor)
    for _ in range(100):
        try:
            owner = process_state(record["controller_pid"])
        except FileNotFoundError:
            break
        if (
            owner["state"] == "Z"
            or owner["start_ticks"] != record["controller_start_ticks"]
        ):
            break
        time.sleep(0.05)
    else:
        raise RuntimeError("Old controller retirement not observed; no continuation")
    receipt = dict(
        observed_utc=datetime.now(timezone.utc).isoformat(),
        controller=record,
        native_exit_observation=native,
        continuation=str(root),
        intentional_orchestration_retirement=True,
        pidfd_bound_signals=True,
        SIGCONT_delivered=continued,
        original_native_outputs_preserved=True,
    )
    write_json(source / "retirement_to_attempt05.json", receipt)
    old = json.loads((source / "native_state.json").read_text())
    old.update(
        status="retired_to_continuation",
        continuation=str(root / source.name),
        scientific_state="heating_accepted_in_continuation",
        sampling_converged=False,
    )
    write_json(source / "native_state.json", old)
    journal(
        root,
        "outcome",
        f"Verified held controller {record['controller_pid']} retired; native heat preserved",
        (source / "retirement_to_attempt05.json",),
    )


def adopt_heating(
    branch: Path,
    state: Path,
    audit: dict,
    active: np.ndarray,
    parm: Any,
    cfg: dict,
    deadline: float,
) -> tuple[Path, bool]:
    """Validate one immutable parent heat result before a new stochastic stream.

    Args:
        branch: Fresh continuation branch.
        state: Its immutable mapped state inputs.
        audit: Original chemical partition and atom mapping receipt.
        active: Exact inherited movable-atom membership.
        parm: Qualified classical carrier topology.
        cfg: Prospective continuation configuration and held-process identities.
        deadline: Original campaign monotonic wall deadline.

    Returns:
        The accepted heat restart and whether a candidate requires a hold.
    """
    root = branch.parent
    source = Path(cfg["adopt_heating"]["source_branch"])
    record = cfg["adopt_heating"]["held_process"]
    expected = cfg["adopt_heating"]["source_manifest_sha256"]
    if digest(source.parent / "manifest.json") != expected:
        raise ValueError("Parent heat manifest identity changed")
    verify_release(source.parent)
    journal(
        root,
        "intent",
        f"Wait for and independently validate native heating {source}; controller remains held",
    )
    native = wait_for_heating(record, source, deadline)
    journal(
        root,
        "outcome",
        f"Native heater {record['native_pid']} exited0; qualified acceptance pending",
    )
    source_process = json.loads((source / "heat/process.json").read_text())
    for name, expected_hash in source_process["input_sha256"].items():
        if digest(source / "heat" / name) != expected_hash:
            raise ValueError("Running heat input identity changed")
    if digest(source / "heat/system.prmtop") != digest(state / "system.prmtop"):
        raise ValueError("Adopted heat topology differs from continuation")
    target = branch / "heat"
    shutil.copytree(source / "heat", target)
    journal(root, "intent", f"Apply full native heat acceptance to {target}")
    accepted = validate_stage(
        target, state / "initial.ncrst", audit, active, parm, "heat", cfg
    )
    accepted["adopted_native_process"] = native
    accepted["source_heat_path"] = str(source / "heat")
    write_json(target / "scientific_acceptance.json", accepted)
    write_json(
        target / "adopted_native_process.json",
        dict(
            native=native,
            original_controller_held=True,
            output_sha256={p.name: digest(p) for p in target.iterdir() if p.is_file()},
        ),
    )
    journal(
        root,
        "outcome",
        f"Inherited heat accepted; candidate_hold={accepted['candidate_hold']}",
        (target / "scientific_acceptance.json", target / "adopted_native_process.json"),
    )
    retire_controller(root, source, record, native)
    return target / "restart.ncrst", accepted["candidate_hold"]
