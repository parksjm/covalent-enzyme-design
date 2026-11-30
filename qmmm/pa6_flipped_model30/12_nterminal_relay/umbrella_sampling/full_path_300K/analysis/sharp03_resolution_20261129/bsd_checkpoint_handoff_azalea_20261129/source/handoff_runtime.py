"""Execute exactly one frozen targeted relay label with native acceptance."""

from __future__ import annotations

from pathlib import Path
from typing import Any

import numpy as np
import parmed
from parmed.amber import Rst7
from parmed.amber.mask import AmberMask

from nyl12_covalent.neb_umbrella_campaign import digest, write_json
from nyl12_covalent.neb_umbrella_runtime import _run_stage
from nyl12_covalent.neb_umbrella_segments import _checkpoint
from nyl12_covalent.relay_targeted import verify_target
from handoff_prefix import validate_prefix
from nyl12_covalent.relay_umbrella_runtime import ensure_diagnostics, native_acceptance


def run_reviewed_target(
    prepared: Path,
    label: str,
    expected_sha256: str,
    expected_count: int,
    stop_after_diagnostic: bool = False,
) -> None:
    """Execute one immutable reviewed target with the declared campaign size."""
    prepared = prepared.resolve(strict=True)
    cfg = verify_target(prepared, expected_sha256)
    if cfg["production_horizon_ps"] != 15.0 or len(cfg["windows"]) != expected_count:
        raise ValueError("Expected frozen15ps joint protocol")
    matches = [row for row in cfg["windows"] if row["label"] == label]
    if len(matches) != 1:
        raise ValueError("Select exactly one declared target label")
    row = matches[0]
    base = prepared.parent
    folder = base / label
    status = folder / "window_status.json"
    if status.exists():
        raise FileExistsError("Target already attempted; reviewed recovery required")
    topology_path = Path(cfg["topology"])
    topology = parmed.load_file(str(topology_path))
    initial = Rst7.open(str(base / row["seed"]))
    baseline = np.asarray(initial.coordinates).reshape(-1, 3).copy()
    active = np.asarray(
        list(AmberMask(topology, cfg["system"]["active_mask"]).Selected())
    )
    qm = list(AmberMask(topology, cfg["system"]["qm_atom_ids_mask"]).Selected())
    if len(baseline) != 104922 or len(active) != 4165 or len(qm) != 98:
        raise ValueError("Audited atom inventory changed")
    movable = np.zeros(len(baseline), dtype=bool)
    movable[active] = True
    restart = base / row["seed"]
    results: list[dict[str, Any]] = []
    prefix = validate_prefix(base, row)
    try:
        for stage_index, spec in enumerate(row["stages"]):
            if stage_index < 3:
                restart = prefix[stage_index]
                results.append(
                    dict(
                        stage=spec["label"],
                        native_accepted=True,
                        pmf_included=False,
                        diagnostics_completed=True,
                    )
                )
                continue
            verify_target(prepared, expected_sha256)
            stage = (base / spec["input"]).parent
            if any(
                (stage / name).exists()
                for name in (
                    "process.json",
                    "input_identity.json",
                    "run.mdout",
                    "restart.ncrst",
                )
            ):
                raise FileExistsError(f"Stage already attempted: {stage}")
            write_json(status, dict(status="running", stage=spec["label"]))
            identity = {
                str(path): digest(path)
                for path in (
                    prepared,
                    topology_path,
                    restart,
                    stage / "run.mdin",
                    stage / "umbrella.RST",
                )
            }
            write_json(
                stage / "input_identity.json",
                dict(
                    sha256=identity,
                    environment=cfg["targets_plan"]["environment"],
                    seed=spec["seed"],
                ),
            )
            restart = _run_stage(
                stage,
                Path(cfg["targets_plan"]["sander"]),
                topology_path,
                restart,
                cfg["targets_plan"]["environment"],
            )
            receipt = native_acceptance(stage, spec["steps"], cfg["temperature_gate_K"])
            checkpoint, _ = _checkpoint(restart, baseline, movable, initial.box)
            receipt.update(checkpoint)
            write_json(stage / "acceptance.json", receipt)
            write_json(
                stage / "sampling_role.json",
                dict(
                    kind=spec["kind"],
                    pmf_included=spec["pmf_included"],
                    sampling_role=spec["sampling_role"],
                ),
            )
            diagnostic_row = dict(row, bias=spec["bias"])
            diagnostic_cfg = dict(
                cfg,
                windows=[
                    diagnostic_row if item["label"] == label else item
                    for item in cfg["windows"]
                ],
            )
            analysis = ensure_diagnostics(
                diagnostic_cfg, diagnostic_row, stage, topology
            )
            if not analysis:
                raise ValueError("Derived native parity diagnostics failed")
            results.append(
                dict(
                    stage=spec["label"],
                    native_accepted=True,
                    pmf_included=spec["pmf_included"],
                    diagnostics_completed=analysis,
                )
            )
            if spec["sampling_role"] == "equilibration_1ps_excluded":
                write_json(
                    folder / f"geometry_checkpoint_{spec['label']}.json",
                    dict(
                        equilibration_ps=sum(
                            1 for item in results if not item["pmf_included"]
                        ),
                        pmf_included=False,
                        sampling_converged=False,
                        automatic_continuation_to_ps=15.0,
                        checkpoint=str(restart),
                        checkpoint_sha256=digest(restart),
                    ),
                )
                if stop_after_diagnostic and len(results) >= 3:
                    write_json(
                        status,
                        dict(
                            status="diagnostic_completed",
                            pmf_included=False,
                            checkpoint=str(restart),
                            stages=results,
                        ),
                    )
                    return
        write_json(
            status,
            dict(
                status="completed",
                production_ps=15.0,
                sampling_converged=False,
                stages=results,
            ),
        )
    except Exception as error:
        write_json(
            status,
            dict(
                status="failed",
                stages=results,
                error=f"{type(error).__name__}: {error}",
            ),
        )
        raise
