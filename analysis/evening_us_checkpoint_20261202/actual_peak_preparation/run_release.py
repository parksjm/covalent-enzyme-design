"""Run three finite DIRECT actual-peak histories with explicit scientific gates."""

from __future__ import annotations

from concurrent.futures import ThreadPoolExecutor
from datetime import datetime, timezone
import json
import logging
from pathlib import Path
import subprocess
import sys
import threading

import numpy as np
from parmed.amber import Rst7
from diagnostics import diagnostics, support
from nyl12_covalent.neb_umbrella_campaign import digest, write_json
from nyl12_covalent.neb_umbrella_runtime import _run_stage
from nyl12_covalent.neb_umbrella_segments import _checkpoint
from nyl12_covalent.relay_umbrella_runtime import native_acceptance

BASE = Path(__file__).resolve().parent
CFG = json.loads((BASE / "prepared.json").read_text())
ENV = {
    "AMBERHOME": "/data/jpc/code/ambertools26/venv",
    "LD_LIBRARY_PATH": "/data/jpc/code/ambertools26/venv/lib",
    "OMP_NUM_THREADS": "1",
    "OPENBLAS_NUM_THREADS": "1",
    "MKL_NUM_THREADS": "1",
}
STOP = threading.Event()


def journal(phase: str, action: str) -> None:
    """Require native append-only provenance before each scientific stage."""
    subprocess.run(
        [
            sys.executable,
            str(BASE / "record_agent_action.py"),
            "--log",
            str(BASE / "actions.jsonl"),
            "--agent",
            "direct_actualpeak07",
            "--phase",
            phase,
            "--action",
            action,
            "--permission-mode",
            "escalated",
            "--reason",
            "PIactualpeakcorrectivesampling3AzaleaCPU36h",
            "--rollback",
            "Newimmutableattempt only; preserveoriginaljobs andeveryfailedstage",
        ],
        check=True,
    )


def verify() -> None:
    """Reject changed frozen source, runtime, parameters or expired budget."""
    if STOP.is_set():
        raise RuntimeError("A sibling scientific gate failed")
    if datetime.now(timezone.utc) >= datetime.fromisoformat(CFG["deadline_utc"]):
        raise TimeoutError("36hour budget expired")
    engine = Path("/data/jpc/code/ambertools26/venv/bin/sander")
    if digest(engine) != CFG["engine_sha256"]:
        raise ValueError("Qualified engine changed")
    for name, sha in json.loads((BASE / "manifest.json").read_text()).items():
        if digest(BASE / name) != sha:
            raise ValueError(f"Frozen source changed:{name}")
    for name, sha in CFG["parameter_sha256"].items():
        if digest(Path(name)) != sha:
            raise ValueError("Slater Koster parameters changed")


def stage_run(row: dict, spec: dict) -> dict:
    """Require native SCC at every step, unchanged exterior and all-proton parity."""
    verify()
    folder = BASE / row["label"]
    stage = folder / spec["label"]
    specs = row["stages"]
    index = specs.index(spec)
    start = (
        Path(row["seed"])
        if index == 0
        else folder / specs[index - 1]["label"] / "restart.ncrst"
    )
    journal(
        "intent",
        f"{row['label']} {spec['label']} steps{spec['steps']} inputSHA{digest(start)}",
    )
    write_json(
        folder / "state.json", {"process_state": "running", "stage": spec["label"]}
    )
    if index == 0:
        prior = Path(CFG["adopt_initial_native_from"]) / row["label"] / spec["label"]
        proofs = {}
        for name in ["run.mdin", "umbrella.RST"]:
            if digest(stage / name) != digest(prior / name):
                raise ValueError("Prior native input does not match new stage")
        if digest(start) != digest(prior / "input.ncrst"):
            raise ValueError("Prior native seed differs")
        if digest(Path(CFG["topology"])) != digest(prior / "topology.prmtop"):
            raise ValueError("Prior topology differs")
        for name in [
            "run.mdout",
            "restart.ncrst",
            "trajectory.nc",
            "umbrella_coordinate.dat",
            "mdinfo",
            "engine.log",
        ]:
            source = prior / name
            proofs[str(source)] = digest(source)
            (stage / name).symlink_to(source)
        (stage / "input.ncrst").symlink_to(start)
        (stage / "topology.prmtop").symlink_to(Path(CFG["topology"]))
        write_json(
            stage / "native_adoption.json",
            {
                "source": str(prior),
                "sha256": proofs,
                "native_input_RNG_exact": True,
                "Hamiltonian_changed": False,
                "raw_outputs_preserved": True,
            },
        )
        checkpoint = stage / "restart.ncrst"
    else:
        checkpoint = _run_stage(
            stage,
            Path("/data/jpc/code/ambertools26/venv/bin/sander"),
            Path(CFG["topology"]),
            start,
            ENV,
        )
    accepted = native_acceptance(stage, spec["steps"], CFG["temperature_gate_K"])
    seed = Rst7.open(row["seed"])
    xyz = np.asarray(seed.coordinates).reshape(-1, 3)
    active = np.zeros(len(xyz), bool)
    active[CFG["active_ids_0based"]] = True
    frozen, final = _checkpoint(checkpoint, xyz, active, seed.box)
    if not np.array_equal(final[~active], xyz[~active]):
        raise ValueError("Frozen exterior changed")
    accepted.update(frozen)
    write_json(stage / "acceptance.json", accepted)
    result = diagnostics(CFG, spec, stage)
    journal(
        "outcome",
        f"Accepted {row['label']} {spec['label']} nativeSCC/all9H/bias/frozen cacheSHA{result['cache_sha256']}",
    )
    write_json(
        folder / "state.json",
        {
            "process_state": "stage_accepted",
            "stage": spec["label"],
            "scientific_acceptance": False,
        },
    )
    return result


def prepare(row: dict) -> dict:
    """Run excluded center ramps and the actual target100step native canary."""
    result = {}
    for spec in row["stages"]:
        if spec["label"] == "60_equilibration_5ps_excluded":
            break
        result = stage_run(row, spec)
    return result


def main() -> None:
    """Gate all production on three completed target canaries, then finite blocks."""
    logging.basicConfig(level=logging.INFO)
    try:
        verify()
        with ThreadPoolExecutor(max_workers=3) as pool:
            results = list(pool.map(prepare, CFG["windows"]))
            if any(
                r["frames"] < 100 or not r["all9_QM_proton_inventory_verified"]
                for r in results
            ):
                raise ValueError("Final target canary inventory/frames gate failed")
            write_json(
                BASE / "canary_acceptance.json",
                {
                    "passed": True,
                    "target100step_canaries": results,
                    "all3required": True,
                    "pooling_authorized": False,
                },
            )
            for label in [
                "60_equilibration_5ps_excluded",
                "70_production_5ps",
                "71_production_10ps",
                "72_production_15ps",
            ]:
                specs = [
                    next(s for s in r["stages"] if s["label"] == label)
                    for r in CFG["windows"]
                ]
                list(pool.map(stage_run, CFG["windows"], specs))
                if "_production_" in label:
                    support(CFG, int(label.split("_")[-1][:-2]))
        write_json(
            BASE / "state.json",
            {
                "process_state": "completed_15ps",
                "sampling_converged": False,
                "accepted_for_pooling": False,
            },
        )
    except Exception as error:
        STOP.set()
        write_json(
            BASE / "failure.json", {"type": type(error).__name__, "error": str(error)}
        )
        journal("outcome", f"Failed closed:{type(error).__name__}:{error}")
        raise


if __name__ == "__main__":
    main()
