"""Finite workers for a four-replica product hydration comparison."""

from __future__ import annotations

from datetime import datetime, timezone
import json
import os
from pathlib import Path
import time

import numpy as np
from parmed.amber import AmberParm

from .deacylation_hydration import write_json
from .hydration_pair_gates import minimization_energy, native_electronic, validate_stage
from .hydration_pair_native import execute, journal, verify_release


def qualify_ledger(root: Path, branch: Path, state: Path, deadline: float) -> dict:
    """Prove native energy invariance to placement of the zeroed QM ledger charge."""
    audit = json.loads((state / "audit.json").read_text())
    folders = [
        execute(
            root,
            branch,
            "spe_primary",
            state / "initial.ncrst",
            state / "system.prmtop",
            deadline,
        )
    ]
    if audit["state"] == "removed":
        folders.append(
            execute(
                root,
                branch,
                "spe_alternate",
                state / "initial.ncrst",
                state / "alternate_ledger.prmtop",
                deadline,
                alternate=True,
            )
        )
    energies = []
    for folder in folders:
        text = (folder / "run.mdout").read_text()
        native_electronic(text, len(audit["partition"]["links"]))
        energies.append(minimization_energy(text)[0])
    if len(energies) == 2 and abs(energies[0] - energies[1]) > 1e-6:
        raise ValueError("Native energy changes with QM ledger location")
    result = dict(
        passed=True,
        energy_kcal_mol=energies,
        absolute_difference_kcal_mol=abs(energies[0] - energies[-1]),
        tolerance_kcal_mol=1e-6,
        native_effective_total_e=0.0,
    )
    write_json(branch / "native_ledger_acceptance.json", result)
    journal(
        root,
        "outcome",
        f"{branch.name} native charge/SPE ledger qualification passed",
        (branch / "native_ledger_acceptance.json",),
    )
    return result


def run(branch: Path) -> dict:
    """Advance one replica through bounded preparation and five production blocks."""
    branch = branch.resolve(strict=True)
    root = branch.parent
    journal(
        root,
        "intent",
        f"Worker preflight {branch.name}",
        (branch / "config.json", root / "manifest.json"),
    )
    provenance = verify_release(root)
    cfg = json.loads((branch / "config.json").read_text())
    if os.sched_getaffinity(0) != {cfg["physical_core"]}:
        raise ValueError("Worker does not own its single approved physical core")
    state = root / "states" / cfg["state"]
    audit = json.loads((state / "audit.json").read_text())
    active = np.load(state / "active.npy")
    parm = AmberParm(str(state / "system.prmtop"))
    write_json(branch / "runtime_provenance.json", provenance | {"manifest": None})
    deadline = time.monotonic() + cfg["max_wall_hours"] * 3600
    status = dict(
        status="qualifying",
        stage="spe",
        accepted_production_ps=0,
        scientific_state="nonequilibrium_preparation",
        sampling_converged=False,
    )
    write_json(branch / "native_state.json", status)
    journal(
        root,
        "outcome",
        f"Worker preflight accepted {branch.name}",
        (branch / "runtime_provenance.json",),
    )
    try:
        qualify_ledger(root, branch, state, deadline)
        start = state / "initial.ncrst"
        for name in (
            "min",
            "canary",
            "equil",
            *(f"production_{i:02d}" for i in range(1, 6)),
        ):
            status.update(
                status="running",
                stage=name,
                updated_utc=datetime.now(timezone.utc).isoformat(),
            )
            write_json(branch / "native_state.json", status)
            folder = execute(
                root, branch, name, start, state / "system.prmtop", deadline
            )
            journal(
                root,
                "intent",
                f"Validate native {branch.name}/{name}",
                (folder / "run.mdout",),
            )
            acceptance = validate_stage(
                folder,
                state / "initial.ncrst",
                audit,
                active,
                parm,
                name.split("_")[0],
                cfg,
            )
            write_json(folder / "scientific_acceptance.json", acceptance)
            journal(
                root,
                "outcome",
                f"Accepted {branch.name}/{name}; candidate_hold={acceptance['candidate_hold']}",
                (folder / "scientific_acceptance.json", folder / "restart.ncrst"),
            )
            if name.startswith("production"):
                status["accepted_production_ps"] += 5
            if acceptance["candidate_hold"]:
                status.update(
                    status="candidate_hold",
                    scientific_state="joint_attack_and_base_geometry_requires_lead_review",
                )
                write_json(branch / "native_state.json", status)
                return status
            start = folder / "restart.ncrst"
    except Exception as exc:
        status.update(status="failed", error=f"{type(exc).__name__}: {exc}")
        write_json(branch / "native_state.json", status)
        journal(
            root,
            "outcome",
            f"Worker {branch.name} STOPPED: {type(exc).__name__}: {exc}",
            (branch / "native_state.json",),
        )
        raise
    status.update(
        status="completed",
        scientific_state="finite_hydration_comparison_complete_not_sampling_converged",
    )
    write_json(branch / "native_state.json", status)
    return status
