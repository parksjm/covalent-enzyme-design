"""Continue accepted matched hydration without changing the scientific method."""

from __future__ import annotations

import argparse
from datetime import datetime, timezone
import json
import os
from pathlib import Path
import sys
import time

ROOT = Path(__file__).resolve().parent
sys.path.insert(0, str(ROOT / "source"))


def parent_ready(parent: Path) -> bool:
    """Require four complete, chemically accepted parents without candidate holds."""
    for name in (f"{s}_seed{i:02d}" for s in ("retained", "removed") for i in (1, 2)):
        state = json.loads((parent / name / "native_state.json").read_text())
        if state["status"] in {"failed", "candidate_hold"}:
            raise ValueError(f"Parent requires review: {name}: {state}")
        if state["status"] != "completed":
            return False
        if state["accepted_production_ps"] != 25:
            raise ValueError("Parent production duration differs from approved 25 ps")
        for stage in range(1, 6):
            gate = json.loads(
                (
                    parent
                    / name
                    / f"production_{stage:02d}"
                    / "scientific_acceptance.json"
                ).read_text()
            )
            if gate["candidate_hold"]:
                raise ValueError("Parent candidate requires lead review")
            if (
                not gate["process_accepted"]
                or not gate["chemical_retention_accepted"]
                or not gate["electronic"]["scc"]["passed"]
                or not gate["boundary"]["box_unchanged"]
                or gate["boundary"]["frozen_max_displacement_A"] != 0
            ):
                raise ValueError("Parent SCC or box acceptance failed")
    return True


def run(branch: Path) -> None:
    """Wait for the matched parent gate, then execute five accepted 5 ps blocks."""
    import numpy as np
    from parmed.amber import AmberParm
    from nyl12_covalent.deacylation_hydration import digest, write_json
    from nyl12_covalent.hydration_pair_gates import validate_stage
    from nyl12_covalent.hydration_pair_native import execute, journal, verify_release

    root = branch.parent
    cfg = json.loads((branch / "config.json").read_text())
    parent = Path(cfg["continuation_parent"])
    deadline = time.monotonic() + 48 * 3600
    journal(
        root,
        "intent",
        f"Continuation preflight {branch.name}",
        (branch / "config.json",),
    )
    verify_release(root)
    if os.sched_getaffinity(0) != {cfg["physical_core"]}:
        raise ValueError("Unexpected continuation affinity")
    status = dict(
        status="queued_parent_gate",
        accepted_production_ps=0,
        parent_accepted_ps=25,
        sampling_converged=False,
        all_waters_MM=True,
    )
    write_json(branch / "native_state.json", status)
    while not parent_ready(parent):
        if time.monotonic() >= deadline:
            raise TimeoutError("Parent completion gate exceeded finite 48 hour budget")
        time.sleep(30)
    state = root / "states" / cfg["state"]
    audit = json.loads((state / "audit.json").read_text())
    active = np.load(state / "active.npy")
    parm = AmberParm(str(state / "system.prmtop"))
    start = parent / branch.name / "production_05/restart.ncrst"
    import shutil

    inherited = branch / "inherited"
    inherited.mkdir()
    for name in ("restart.ncrst", "scientific_acceptance.json", "process.json"):
        shutil.copy2(start.parent / name, inherited / name)
    start = inherited / "restart.ncrst"
    write_json(
        inherited / "provenance.json",
        dict(
            parent=str(parent / branch.name),
            sha256={p.name: digest(p) for p in inherited.iterdir() if p.is_file()},
        ),
    )
    journal(root, "outcome", f"Accepted immutable 25ps restart {branch.name}", (start,))
    for number in range(1, 6):
        name = f"production_{number:02d}"
        status.update(
            status="running",
            stage=name,
            updated_utc=datetime.now(timezone.utc).isoformat(),
        )
        write_json(branch / "native_state.json", status)
        folder = execute(root, branch, name, start, state / "system.prmtop", deadline)
        journal(
            root,
            "intent",
            f"Validate continuation {branch.name}/{name}",
            (folder / "run.mdout",),
        )
        gate = validate_stage(
            folder, state / "initial.ncrst", audit, active, parm, "production", cfg
        )
        write_json(folder / "scientific_acceptance.json", gate)
        status["accepted_production_ps"] += 5
        journal(
            root,
            "outcome",
            f"Accepted continuation {branch.name}/{name}; candidate={gate['candidate_hold']}",
            (folder / "scientific_acceptance.json", folder / "restart.ncrst"),
        )
        if gate["candidate_hold"]:
            status.update(status="candidate_hold")
            write_json(branch / "native_state.json", status)
            return
        start = folder / "restart.ncrst"
    status.update(
        status="completed", total_accepted_production_ps=50, review_required=True
    )
    write_json(branch / "native_state.json", status)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("branch", type=Path)
    arguments = parser.parse_args()
    branch_path = arguments.branch.resolve(strict=True)
    try:
        run(branch_path)
    except Exception as error:
        from nyl12_covalent.deacylation_hydration import write_json
        from nyl12_covalent.hydration_pair_native import journal

        current_path = branch_path / "native_state.json"
        current = json.loads(current_path.read_text()) if current_path.exists() else {}
        current.update(status="failed", error=f"{type(error).__name__}: {error}")
        write_json(current_path, current)
        journal(
            branch_path.parent,
            "outcome",
            f"Continuation STOPPED: {error}",
            (current_path,),
        )
        raise
