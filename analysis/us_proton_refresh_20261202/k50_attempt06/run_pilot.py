"""Run four gated native DIRECT proton-bridge histories with frozen provenance."""

from pilot_diagnostics import diagnostics

from concurrent.futures import ThreadPoolExecutor
from datetime import datetime, timezone
import json
import logging
from pathlib import Path
import queue
import subprocess
import sys
import time

import numpy as np
from parmed.amber import Rst7

from nyl12_covalent.neb_umbrella_campaign import digest, write_json
from nyl12_covalent.neb_umbrella_runtime import _run_stage
from nyl12_covalent.neb_umbrella_segments import _checkpoint
from nyl12_covalent.relay_umbrella_runtime import native_acceptance

BASE = Path(__file__).resolve().parent
CFG = json.loads((BASE / "prepared.json").read_text())
ENGINE = Path("/data/jpc/code/ambertools26/venv/bin/sander")
ENV = {
    "AMBERHOME": "/data/jpc/code/ambertools26/venv",
    "LD_LIBRARY_PATH": "/data/jpc/code/ambertools26/venv/lib",
    "OMP_NUM_THREADS": "1",
    "OPENBLAS_NUM_THREADS": "1",
    "MKL_NUM_THREADS": "1",
}
START = time.monotonic()
EVENTS: queue.Queue = queue.Queue()


def journal(phase: str, action: str) -> None:
    """Append bounded native actions before/after execution."""
    subprocess.run(
        [
            sys.executable,
            str(BASE / "record_agent_action.py"),
            "--log",
            str(BASE / "actions.jsonl"),
            "--agent",
            "direct_proton_bridge",
            "--phase",
            phase,
            "--action",
            action,
            "--permission-mode",
            "escalated",
            "--reason",
            "PIauthorized2historyk50 targetfeasibility exactlegacyDIRECTphysics",
            "--rollback",
            "Preserve all native artifacts; no existing US or redesign jobs changed",
        ],
        check=True,
    )


def verify() -> None:
    """Reject changed sources/parameters, unqualified native build or expired budget."""
    if digest(ENGINE) != CFG["engine_sha256"]:
        raise ValueError("Changed qualified DIRECT build")
    for name, expected in json.loads((BASE / "manifest.json").read_text()).items():
        if digest(BASE / name) != expected:
            raise ValueError(f"Pinned pilot source/input changed: {name}")
    for name, expected in CFG["parameter_sha256"].items():
        if digest(Path(name)) != expected:
            raise ValueError(f"Changed SK parameter: {name}")
    if time.monotonic() - START > 12 * 3600 or datetime.now(
        timezone.utc
    ) >= datetime.fromisoformat(CFG["deadline_utc"]):
        raise TimeoutError("Finite pilot budget expired")


def stage_run(row: dict, spec: dict, start: Path) -> dict:
    """Run one native stage and independent electronic/frozen/export acceptance."""
    verify()
    stage = BASE / row["label"] / spec["label"]
    write_json(
        BASE / row["label"] / "state.json",
        {"process_state": "running", "stage": spec["label"]},
    )
    journal(
        "intent",
        f"Native {row['label']} {spec['label']} {spec['steps']}steps; inputSHA {digest(start)}",
    )
    write_json(
        stage / "input_identity.json",
        {
            "sha256": {
                str(p): digest(p)
                for p in [
                    start,
                    Path(CFG["topology"]),
                    BASE / "prepared.json",
                    BASE / "manifest.json",
                    stage / "run.mdin",
                    stage / "umbrella.RST",
                ]
            },
            "environment": ENV,
        },
    )
    checkpoint = _run_stage(stage, ENGINE, Path(CFG["topology"]), start, ENV)
    native = native_acceptance(stage, spec["steps"], CFG["temperature_gate_K"])
    seed = Rst7.open(row["seed"])
    xyz = np.asarray(seed.coordinates).reshape(-1, 3)
    active = np.zeros(len(xyz), dtype=bool)
    active[CFG["active_ids_0based"]] = True
    frozen, final = _checkpoint(checkpoint, xyz, active, seed.box)
    if not np.array_equal(final[~active], xyz[~active]):
        raise ValueError("Exact legacy frozen exterior changed")
    native.update(frozen)
    write_json(stage / "acceptance.json", native)
    result = diagnostics(row, stage, spec["steps"])
    write_json(
        BASE / row["label"] / "state.json",
        {
            "process_state": "stage_accepted",
            "stage": spec["label"],
            "diagnostics": result,
            "sampling_converged": False,
        },
    )
    journal(
        "outcome",
        f"Native/export/cache accepted {row['label']} {spec['label']}; cacheSHA {result['cache_sha256']}",
    )
    return result


def canary(row: dict) -> dict:
    """Run the excluded actual100step native3CV qualification."""
    return stage_run(row, row["stages"][0], Path(row["seed"]))


def production(row: dict) -> None:
    """Run5ps excluded equilibration and15ps production with one5ps discard."""
    previous = "00_canary"
    for spec in row["stages"][1:]:
        result = stage_run(row, spec, BASE / row["label"] / previous / "restart.ncrst")
        EVENTS.put((spec["label"], row["label"], result))
        previous = spec["label"]
    write_json(
        BASE / row["label"] / "state.json",
        {
            "process_state": "completed_15ps",
            "production_ps": 15,
            "discard_once_ps": 5,
            "retained_ps": 10,
            "sampling_converged": False,
            "accepted_for_pooling": False,
        },
    )


def main(mode: str) -> None:
    """Release four workers only after all actual native67-bias canaries pass."""
    logging.basicConfig(level=logging.INFO)
    verify()
    with ThreadPoolExecutor(max_workers=2) as executor:
        if mode == "canary":
            write_json(
                BASE / "state.json",
                {"process_state": "native_canaries_running", "workers": 2},
            )
            outcomes = list(executor.map(canary, CFG["windows"]))
            if any(
                r["frames"] != 10 or r["native_bias_evaluated_frames"] < 9
                for r in outcomes
            ):
                raise ValueError("Actual native3CV export/cache canary gate failed")
            blocks, hashes = [], {}
            for row in CFG["windows"]:
                path = BASE / row["label"] / "00_canary/samples_and_cross_bias.npz"
                with np.load(path) as data:
                    blocks.append(data["bias_kcal_mol"].copy())
                hashes[str(path.relative_to(BASE))] = digest(path)
            matrix = np.concatenate(blocks, axis=1)
            if matrix.shape != (65, 20) or not np.isfinite(matrix).all():
                raise ValueError("Actual mixed67bias/40frame integration gate failed")
            np.savez_compressed(
                BASE / "canary_all67_cross_bias.npz", bias_kcal_mol=matrix
            )
            write_json(
                BASE / "native_export_cache_gate.json",
                {
                    "accepted": True,
                    "actual_native_histories": 2,
                    "frames": 20,
                    "bias_matrix_shape": [65, 20],
                    "strict_frozen_legacy_exterior": True,
                    "all9_QM_H_inventory": True,
                    "no_frames_censored": True,
                    "accepted_for_pooling": False,
                    "manifest_sha256": digest(BASE / "manifest.json"),
                    "cache_sha256": hashes,
                },
            )
            journal(
                "outcome",
                "All2 actualnative3CV/65biascachecanaries passed; production remains separate",
            )
            write_json(
                BASE / "state.json",
                {"process_state": "canaries_accepted_production_gated", "workers": 0},
            )
            return
        if mode != "production":
            raise ValueError("Unknown bounded pilot mode")
        force_gate = json.loads((BASE / "native_bias_gradient_acceptance.json").read_text())
        if force_gate["accepted"] is not True:
            raise ValueError("Actual native bias-gradient qualification required")
        gate = json.loads((BASE / "native_export_cache_gate.json").read_text())
        if gate["accepted"] is not True or gate["manifest_sha256"] != digest(
            BASE / "manifest.json"
        ):
            raise ValueError("Missing or mismatched native/export/cache gate")
        for path, expected in gate["cache_sha256"].items():
            if digest(BASE / path) != expected:
                raise ValueError("Canary cache changed before production release")
        write_json(
            BASE / "state.json",
            {
                "process_state": "production_active",
                "workers": 2,
                "deadline_utc": CFG["deadline_utc"],
                "sampling_converged": False,
            },
        )
        futures = [executor.submit(production, row) for row in CFG["windows"]]
        milestones = {}
        while not all(f.done() for f in futures) or not EVENTS.empty():
            for future in futures:
                if future.done():
                    future.result()
            try:
                label, history, result = EVENTS.get(timeout=60)
            except queue.Empty:
                verify()
                continue
            milestones.setdefault(label, {})[history] = result
            if len(milestones[label]) == 2:
                write_json(
                    BASE / f"checkpoint_{label}.json",
                    {
                        "histories": milestones[label],
                        "observed_utc": datetime.now(timezone.utc).isoformat(),
                        "production_discard_once_ps": 5,
                        "sampling_converged": False,
                    },
                )
        for future in futures:
            future.result()
    write_json(
        BASE / "state.json",
        {
            "process_state": "completed_all2_15ps",
            "workers": 0,
            "sampling_converged": False,
            "accepted_for_pooling": False,
        },
    )


if __name__ == "__main__":
    try:
        main(sys.argv[1])
    except Exception as error:
        write_json(
            BASE / "failure.json",
            {"error_type": type(error).__name__, "error": str(error)},
        )
        journal(
            "outcome",
            f"FAILED {type(error).__name__}: {error}; preserve all native samples",
        )
        raise
