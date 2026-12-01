"""Run source-pinned finite histories with native 5 ps acceptance checkpoints."""

from __future__ import annotations

from concurrent.futures import ThreadPoolExecutor, as_completed
from datetime import datetime, timezone
import json
import os
import shutil
from pathlib import Path
import subprocess
import sys
import time

import numpy as np
import parmed
from parmed.amber import Rst7
from parmed.amber.mask import AmberMask

from nyl12_covalent.neb_umbrella_campaign import digest, write_json
from nyl12_covalent.neb_umbrella_runtime import _run_stage
from nyl12_covalent.neb_umbrella_segments import _checkpoint
from nyl12_covalent.relay_targeted import verify_hashes
from nyl12_covalent.relay_umbrella_runtime import ensure_diagnostics, native_acceptance

BASE = Path(__file__).resolve().parent


def journal(phase: str, action: str) -> None:
    """Append required operational records before dependent native work."""
    subprocess.run(
        [
            sys.executable,
            str(BASE / "record_agent_action.py"),
            "--log",
            str(BASE / "actions.jsonl"),
            "--agent",
            "relay_targeted_late_20261201",
            "--phase",
            phase,
            "--action",
            action,
            "--permission-mode",
            "escalated",
            "--reason",
            "PIapproved targeted12history stronger joint umbrellas; source-bound scientific and resource gates",
            "--rollback",
            "Preserve all artifacts; stop only identified release children",
        ],
        check=True,
    )


def verify() -> dict:
    """Verify all frozen source/input/runtime identities before each stage."""
    path = BASE / "frozen_inputs.json"
    if digest(path) != (BASE / "frozen_inputs.sha256").read_text().strip():
        raise ValueError("Frozen manifest changed")
    verify_hashes(json.loads(path.read_text()))
    manifest = json.loads((BASE / "manifest.json").read_text())
    verify_hashes(manifest["runtime_sha256"])
    return manifest


def run_history(label: str) -> None:
    """Execute one history; fail on native/SCC/parity/frozen-boundary errors."""
    manifest = verify()
    if label.startswith("canary_"):
        manifest = json.loads((BASE / "canary_manifest.json").read_text())
    job = next(j for j in manifest["jobs"] if j["label"] == label)
    cfg = json.loads(Path(job["prepared"]).read_text())
    row = cfg["windows"][0]
    folder = Path(job["prepared"]).parent
    status = folder / "window_status.json"
    if status.exists():
        raise FileExistsError("History already attempted")
    topology = parmed.load_file(cfg["topology"])
    initial = Rst7.open(job["restart"])
    baseline = np.asarray(initial.coordinates).reshape(-1, 3).copy()
    active = list(AmberMask(topology, cfg["system"]["active_mask"]).Selected())
    qm = list(AmberMask(topology, cfg["system"]["qm_atom_ids_mask"]).Selected())
    if baseline.shape != (104922, 3) or len(active) != 4165 or len(qm) != 98:
        raise ValueError("Physical inventory changed")
    movable = np.zeros(len(baseline), dtype=bool)
    movable[active] = True
    restart = Path(job["restart"])
    records = []
    try:
        for spec in row["stages"]:
            verify()
            if shutil.disk_usage(BASE).free < 15 * 1024**3:
                raise OSError("Required15GiB free disk reserve unavailable")
            if time.time() > float((BASE / "deadline_epoch.txt").read_text()):
                raise TimeoutError("Release48h budget expired before next stage")
            stage = Path(spec["input"]).parent
            journal(
                "intent",
                f"Native stage {label}/{stage.name}; input {digest(stage / 'run.mdin')}; restart {digest(restart)}",
            )
            write_json(status, dict(status="running", stage=stage.name, stages=records))
            write_json(
                stage
                / (
                    "recovery_input_identity.json"
                    if (stage / "adopted_native.json").exists()
                    else "input_identity.json"
                ),
                dict(
                    sha256={
                        str(p): digest(p)
                        for p in [
                            restart,
                            Path(cfg["topology"]),
                            stage / "run.mdin",
                            stage / "umbrella.RST",
                        ]
                    },
                    environment=cfg["targets_plan"]["environment"],
                    lineage=job["lineage"],
                ),
            )
            if (stage / "adopted_native.json").exists():
                adoption = json.loads((stage / "adopted_native.json").read_text())
                verify_hashes(adoption["source_sha256"])
                process = json.loads((stage / "process.json").read_text())
                if process["exit_status"] != 0:
                    raise ValueError("Adopted process did not exit successfully")
                restart = stage / "restart.ncrst"
            else:
                restart = _run_stage(
                    stage,
                    Path(cfg["targets_plan"]["sander"]),
                    Path(cfg["topology"]),
                    restart,
                    cfg["targets_plan"]["environment"],
                )
            receipt = native_acceptance(stage, spec["steps"], cfg["temperature_gate_K"])
            checkpoint, _ = _checkpoint(restart, baseline, movable, initial.box)
            broken = []
            endpoint = np.asarray(Rst7.open(str(restart)).coordinates).reshape(-1, 3)
            qm_set = set(qm)
            for bond in topology.bonds:
                first, second = bond.atom1.idx, bond.atom2.idx
                if first not in qm_set or second not in qm_set:
                    continue
                if bond.atom1.atomic_number == 1 or bond.atom2.atomic_number == 1:
                    continue
                if {first + 1, second + 1} == {19916, 19929}:
                    continue
                reference = np.linalg.norm(baseline[first] - baseline[second])
                actual = np.linalg.norm(endpoint[first] - endpoint[second])
                if actual > max(2.5, reference + 1.0):
                    broken.append([first + 1, second + 1, float(actual)])
            write_json(
                stage / "chemical_retention.json",
                dict(
                    nonreactive_QM_heavy_bond_fragmentation=broken,
                    passed=not broken,
                    HG1_allowed_owners=[13916, 13905, 19929],
                    intended_scissile_C_N_change_permitted=True,
                    no_proton_state_censoring=True,
                    sampling_converged=False,
                ),
            )
            if broken:
                raise ValueError(f"Nonreactive QM bond fragmentation: {broken}")
            receipt.update(checkpoint)
            write_json(stage / "acceptance.json", receipt)
            write_json(
                stage / "sampling_role.json",
                dict(
                    kind=spec["kind"],
                    pmf_included=spec["pmf_included"],
                    sampling_role=spec["sampling_role"],
                    lineage=job["lineage"],
                ),
            )
            diagnostic_cfg = dict(cfg, windows=[dict(row, bias=spec["bias"])])
            if not ensure_diagnostics(
                diagnostic_cfg, diagnostic_cfg["windows"][0], stage, topology
            ):
                raise RuntimeError("Native bias/proton diagnostics failed")
            records.append(
                dict(
                    stage=stage.name,
                    native_accepted=True,
                    pmf_included=spec["pmf_included"],
                    checkpoint_sha256=digest(restart),
                    diagnostics_completed=True,
                )
            )
            write_json(
                status,
                dict(
                    status="running",
                    stages=records,
                    sampling_converged=False,
                    chemical_retention="See per-stage uncensored diagnostics",
                ),
            )
            journal(
                "outcome",
                f"Accepted {label}/{stage.name}; SCC/frozen/parity passed; restart {digest(restart)}; no sampling convergence claim",
            )
        write_json(
            status,
            dict(
                status="completed",
                production_ps=15 if job["lineage"]["new_history"] else 30,
                stages=records,
                lineage=job["lineage"],
                sampling_converged=False,
                scientific_acceptance=False,
            ),
        )
    except Exception as error:
        write_json(
            status,
            dict(
                status="failed",
                stages=records,
                error=f"{type(error).__name__}: {error}",
            ),
        )
        journal(
            "outcome",
            f"FAILED {label}: {type(error).__name__}: {error}; all evidence retained",
        )
        raise


def main() -> None:
    """Launch at most18singleCPU children under one finite wall-time cap."""
    manifest = verify()
    canary = json.loads((BASE / "canary_acceptance.json").read_text())
    if not canary["passed"] or not canary["actual_stage_to_cache_parity_passed"]:
        raise ValueError("Qualified paired native canary required")
    started = time.time()
    (BASE / "deadline_epoch.txt").write_text(str(started + 48 * 3600))
    journal(
        "intent",
        "Start finite12history native release; max12CPU; noGPU;48hcap; threecenters twoindependentlineages two nativeprotonstarts15ps production; k75/100/100;15GiB reserve;24GiB outputbudget",
    )
    failures = []
    with ThreadPoolExecutor(max_workers=manifest["max_workers"]) as pool:
        futures = {
            pool.submit(
                subprocess.run,
                [sys.executable, str(Path(__file__)), "history", job["label"]],
                env=os.environ.copy(),
            ): job["label"]
            for job in manifest["jobs"]
        }
        for future in as_completed(futures):
            result = future.result()
            if result.returncode:
                failures.append(
                    dict(label=futures[future], exit_status=result.returncode)
                )
            write_json(
                BASE / "native_state.json",
                dict(
                    observed_utc=datetime.now(timezone.utc).isoformat(),
                    failed=failures,
                    completed=sum(f.done() for f in futures),
                    total=len(futures),
                    sampling_converged=False,
                    scientific_acceptance=False,
                ),
            )
    journal(
        "outcome",
        f"Finite release exited; failed={failures}; runtime_seconds={time.time() - started:.1f}; scientific acceptance remains separate",
    )
    if failures:
        raise SystemExit(1)


if __name__ == "__main__":
    if len(sys.argv) == 3 and sys.argv[1] == "history":
        run_history(sys.argv[2])
    else:
        main()
