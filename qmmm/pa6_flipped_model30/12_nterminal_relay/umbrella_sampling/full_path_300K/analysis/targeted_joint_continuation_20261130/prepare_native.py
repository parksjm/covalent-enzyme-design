"""Freeze one bounded 18-history native release on qualified Azalea."""

from __future__ import annotations

from dataclasses import asdict
import json
from pathlib import Path
import shutil
from typing import Any

import numpy as np
from parmed.amber import Rst7

from nyl12_covalent.neb_umbrella_campaign import digest, write_json
from nyl12_covalent.relay_joint_prepare import stage_schedule
from nyl12_covalent.relay_targeted import target_stage_input, verify_hashes
from nyl12_covalent.relay_umbrella_cv import RelayBiasWindow, raw_features

BASE = Path(__file__).resolve().parent


def materialize(
    label: str,
    cfg: dict[str, Any],
    row: dict[str, Any],
    restart: Path,
    schedule: list[dict[str, Any]],
    index: int,
    lineage: dict,
) -> dict:
    """Freeze native inputs for one explicit history without editing its parent."""
    folder = BASE / "histories_attempt03" / label
    folder.mkdir(parents=True)
    shutil.copyfile(restart, folder / "seed.ncrst")
    source = (BASE / "source_dimer.mdin").read_text()
    stages = []
    for number, spec in enumerate(schedule, 1):
        stage = folder / f"{number:02d}_{spec['role']}"
        stage.mkdir()
        seed = 2031300000 + index * 100 + number
        mdin = target_stage_input(
            source,
            spec["kind"],
            seed,
            cfg["system"]["active_mask"],
            fresh=lineage["new_history"] and number == 1,
            steps=spec["steps"],
        )
        (stage / "run.mdin").write_text(mdin)
        bias = RelayBiasWindow(
            tuple(row["bias"]["feature_names"]),
            tuple(spec["centers_A"]),
            tuple(row["bias"]["force_constants"]),
        )
        (stage / "umbrella.RST").write_text(bias.restraint_text())
        stages.append(
            dict(
                label=stage.name,
                input=str(stage / "run.mdin"),
                steps=spec["steps"],
                kind=spec["kind"],
                pmf_included=spec["role"] == "production",
                sampling_role=spec["role"],
                bias=asdict(bias),
                seed=seed,
            )
        )
    row = dict(row, label=label, seed=str(folder / "seed.ncrst"), stages=stages)
    child = dict(
        cfg,
        topology=str(BASE / "system.prmtop"),
        windows=[row],
        targets_plan=dict(
            cfg["targets_plan"],
            environment=dict(
                cfg["targets_plan"]["environment"], OPENBLAS_NUM_THREADS="1"
            ),
        ),
        production_horizon_ps=15.0 if lineage["new_history"] else 30.0,
    )
    path = folder / "prepared.json"
    write_json(path, child)
    return dict(
        label=label,
        prepared=str(path),
        restart=str(folder / "seed.ncrst"),
        lineage=lineage,
    )


def main() -> None:
    """Prepare twelve exact continuations plus six before/after late controls."""
    source_hashes = json.loads((BASE / "source_manifest.json").read_text())
    verify_hashes({str(BASE / p): v for p, v in source_hashes.items()})
    parents = json.loads((BASE / "parent_records.json").read_text())
    jobs = []
    for index, record in enumerate(parents):
        cfg = json.loads(
            (BASE / "assets" / record["label"] / "parent_prepared.json").read_text()
        )
        row = record["parent_row"]
        if (
            digest((BASE / "assets" / record["label"] / "parent_prepared.json"))
            != record["parent_sha256"]
        ):
            raise ValueError("Parent preparation changed")
        for spec in row["stages"]:
            stage = BASE / "assets" / record["label"] / "prefix" / spec["label"]
            receipt = json.loads((stage / "acceptance.json").read_text())
            if (
                not receipt["accepted"]
                or not receipt["every_integration_step_SCC_converged"]
                or receipt["completed_steps"] != spec["steps"]
            ):
                raise ValueError(f"Invalid parent prefix: {stage}")
        restart = Path(record["asset_restart"])
        if digest(restart) != record["checkpoint_sha256"]:
            raise ValueError("Source checkpoint changed")
        schedule = [
            dict(
                role="production",
                kind="production",
                steps=10000,
                centers_A=row["bias"]["centers_A"],
            )
            for _ in range(3)
        ]
        lineage = dict(
            new_history=False,
            logical_state_id=f"{Path(record['parent_prepared']).parent.name}/{record['label']}",
            continuation_from_ps=15.0,
            discard_once_ps=5.0,
            prefix_replacement=True,
            parent_record=record,
        )
        jobs.append(
            materialize(record["label"], cfg, row, restart, schedule, index, lineage)
        )
    late = {r["label"]: r for r in parents if r["label"].startswith("late_")}
    for center_index, center in enumerate(
        [[0.75, 1.25, 0.35], [0.95, 1.15, 0.45], [0.90, 1.10, 0.60]], 1
    ):
        for role in ["before", "after"]:
            parent = late[f"late_center{1 if center_index < 3 else 2}_{role}"]
            restart = Path(parent["asset_restart"])
            rst = Rst7.open(str(restart))
            xyz = np.asarray(rst.coordinates).reshape(-1, 3)
            values = raw_features(xyz, rst.box)
            lengths = {
                atom: float(np.linalg.norm(xyz[13916] - xyz[atom - 1]))
                for atom in [13916, 13905, 19929]
            }
            owner = min(lengths, key=lengths.get)
            if lengths[owner] > 1.45:
                raise ValueError("Seed HG1 unassigned")
            label = f"late_joint_{center_index:02d}_{role}"
            target = dict(
                centers_A=center,
                source_features_A=[values[n] for n in ["q_acyl", "q_act", "q_del"]],
            )
            row = dict(
                parent["parent_row"],
                bias=asdict(
                    RelayBiasWindow(
                        ("q_acyl", "q_act", "q_del"), tuple(center), (25.0, 50.0, 25.0)
                    )
                ),
            )
            cfg = json.loads(
                (BASE / "assets" / parent["label"] / "parent_prepared.json").read_text()
            )
            lineage = dict(
                new_history=True,
                parent_label=parent["label"],
                source_lineage=parent["parent_row"]["source_lineage"],
                actual_HG1_owner=owner,
                HG1_distances_A=lengths,
                allowed_HG1_owners=[13916, 13905, 19929],
                measured_features_A=values,
                discard_once_ps=5.0,
                equilibration_excluded=True,
                no_proton_state_censoring=True,
            )
            jobs.append(
                materialize(
                    label, cfg, row, restart, stage_schedule(target), len(jobs), lineage
                )
            )
    runtime_path = BASE / "runtime_expected_sha256.json"
    runtime = json.loads(runtime_path.read_text())
    verify_hashes(runtime)
    manifest = dict(
        jobs=jobs,
        max_workers=18,
        wall_hours=48,
        runtime_sha256=runtime,
        parent_prefix_preserved=True,
        chemical_retention="Separate diagnostics gate; all valid states retained",
        sampling_converged=False,
        scientific_acceptance=False,
    )
    write_json(BASE / "manifest.json", manifest)
    pins = {
        str(p): digest(p)
        for p in BASE.rglob("*")
        if p.is_file() and p.name not in ["launch.log", "transport.jsonl"]
    }
    write_json(BASE / "frozen_inputs.json", pins)
    (BASE / "frozen_inputs.sha256").write_text(
        digest(BASE / "frozen_inputs.json") + "\n"
    )


if __name__ == "__main__":
    main()
