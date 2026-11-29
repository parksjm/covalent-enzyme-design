"""Freeze targeted joint relay histories using immutable accepted native seeds."""

from __future__ import annotations

from collections.abc import Callable
from dataclasses import asdict
import json
from pathlib import Path
import re
import shutil
from typing import Any

from nyl12_covalent.neb_umbrella_campaign import digest, write_json
from nyl12_covalent.relay_targeted import _absolute, target_stage_input, verify_hashes
from nyl12_covalent.relay_umbrella_cv import RelayBiasWindow


def stage_schedule(target: dict[str, Any]) -> list[dict[str, Any]]:
    """Declare excluded approach/diagnostic/equilibration then three production blocks."""
    import numpy as np

    center = np.asarray(target["centers_A"], dtype=float)
    start = np.asarray(target["source_features_A"], dtype=float)
    if start.shape != (3,) or center.shape != (3,) or not np.isfinite(start).all():
        raise ValueError("Require finite three-coordinate restart and center")
    # Limit each newly imposed harmonic center displacement to <= 2 kcal/mol.
    displacement_energy = float(np.sum(np.array([25, 50, 25]) * (start - center) ** 2))
    count = max(1, int(np.ceil(np.sqrt(displacement_energy / 2.0))))
    stages = []
    for index in range(1, count):
        stages.append(
            dict(
                role="approach_ramp_excluded",
                kind="equil",
                steps=2000,
                centers_A=(start + (center - start) * index / count).tolist(),
            )
        )
    for role, kind, steps in [
        *[("equilibration_1ps_excluded", "equil", 2000)] * 5,
        *[("production", "production", 10000)] * 3,
    ]:
        stages.append(
            dict(role=role, kind=kind, steps=steps, centers_A=center.tolist())
        )
    return stages


def validate_joint_targets(targets: list[dict[str, Any]]) -> None:
    """Reject missing, unsafe, or physically inconsistent joint target definitions."""
    if not targets or len(targets) > 32:
        raise ValueError("Require one to 32 explicit joint histories")
    for target in targets:
        if target["feature_names"] != ["q_acyl", "q_act", "q_del"]:
            raise ValueError(
                "Joint coordinates must be ordered acyl, activation, delivery"
            )
        if target["force_constants"] != [25.0, 50.0, 25.0]:
            raise ValueError("Joint coefficients must be explicitly (25,50,25)")
        if len(target["source_features_A"]) != 3:
            raise ValueError("Require three measured restart coordinates")
        if target["source_lineage"]["hg1_owner"] not in (13905, 13916):
            raise ValueError("Require native Nalpha or OG1 seed owner")
        RelayBiasWindow(
            tuple(target["feature_names"]),
            tuple(target["centers_A"]),
            tuple(target["force_constants"]),
        )


def prepare_reviewed_targets(
    plan_path: Path, output_name: str, validator: Callable[[list[dict[str, Any]]], None]
) -> Path:
    """Prepare a named child after its explicit scientific plan validator passes."""
    plan_path = plan_path.resolve(strict=True)
    plan = json.loads(plan_path.read_text())
    parent_path = _absolute(plan["parent_prepared"])
    parent = json.loads(parent_path.read_text())
    if digest(parent_path) != parent_path.with_suffix(".sha256").read_text().strip():
        raise ValueError("Parent prepared hash mismatch")
    topology = _absolute(plan["topology"])
    source_mdin = _absolute(plan["source_mdin"])
    sander = _absolute(plan["sander"])
    verify_hashes(plan["runtime_sha256"])
    verify_hashes(plan["source_manifest"])
    if str(sander) not in plan["runtime_sha256"]:
        raise ValueError("Runtime manifest must pin the engine")
    for name, expected in parent["frozen_files_sha256"].items():
        if digest(parent_path.parent / name) != expected:
            raise ValueError(f"Parent scientific input changed: {name}")
    if digest(topology) != digest(parent_path.parent / parent["topology"]):
        raise ValueError("Topology differs from accepted parent topology")
    output = Path(plan["output"])
    if (
        not output.is_absolute()
        or output.name != output_name
        or output.parent.resolve() != plan_path.parent
    ):
        raise ValueError("Output must be the existing campaign's named child")
    validator(plan["targets"])
    source = source_mdin.read_text()
    active = parent["system"]["active_mask"]
    rows: list[dict[str, Any]] = []
    labels: set[str] = set()
    seeds: set[int] = set()
    for target in plan["targets"]:
        label = target["label"]
        if not re.fullmatch(r"[A-Za-z0-9][A-Za-z0-9_-]*", label) or label in labels:
            raise ValueError("Target labels must be unique safe directory names")
        labels.add(label)
        seed = target["initial_ig"]
        if type(seed) is not int or not 0 < seed <= 2147483647 - 100 + 1:
            raise ValueError("Seed and all stage offsets must be positive int32")
        schedule = stage_schedule(target)
        stage_seeds = set(range(seed, seed + len(schedule)))
        if seeds & stage_seeds:
            raise ValueError("Stage seeds must be unique within and across targets")
        seeds.update(stage_seeds)
        if target["force_constants"] != [25.0, 50.0, 25.0]:
            raise ValueError("Target coefficients must be explicitly (25,50,25)")
        bias = RelayBiasWindow(
            tuple(target["feature_names"]),
            tuple(target["centers_A"]),
            tuple(target["force_constants"]),
        )
        restart = _absolute(target["source_restart"])
        if digest(restart) != target["source_restart_sha256"]:
            raise ValueError("Source restart hash mismatch")
        stages = []
        for index, spec in enumerate(schedule):
            kind, steps = spec["kind"], spec["steps"]
            name = f"{index + 1:02d}_{spec['role']}"
            stage_bias = RelayBiasWindow(
                tuple(target["feature_names"]),
                tuple(spec["centers_A"]),
                tuple(target["force_constants"]),
            )
            stage_seed = seed + index
            text = target_stage_input(
                source, kind, stage_seed, active, fresh=index == 0, steps=steps
            )
            stages.append(
                dict(
                    label=name,
                    kind=kind,
                    steps=steps,
                    pmf_included=spec["role"] == "production",
                    sampling_role=spec["role"],
                    bias=asdict(stage_bias),
                    seed=stage_seed,
                    input=f"{label}/{name}/run.mdin",
                    text=text,
                )
            )
        rows.append(
            dict(
                label=label,
                seed=f"{label}/seed.ncrst",
                bias=asdict(bias),
                biased_cv_names=list(bias.feature_names),
                stages=stages,
                source_restart=str(restart),
                source_restart_sha256=digest(restart),
                source_lineage=target.get("source_lineage"),
                validation=target.get("validation", {}),
            )
        )
    if not rows:
        raise ValueError("Joint targets are required")
    output.mkdir(exist_ok=False)
    frozen: dict[str, str] = {}
    shutil.copyfile(source_mdin, output / "source.mdin")
    frozen["source.mdin"] = digest(output / "source.mdin")
    for row in rows:
        folder = output / row["label"]
        folder.mkdir()
        seed_path = output / row["seed"]
        shutil.copyfile(row["source_restart"], seed_path)
        frozen[row["seed"]] = digest(seed_path)
        for spec in row["stages"]:
            mdin = output / spec["input"]
            mdin.parent.mkdir()
            mdin.write_text(spec.pop("text"))
            rst = mdin.with_name("umbrella.RST")
            rst.write_text(RelayBiasWindow(**spec["bias"]).restraint_text())
            for path in (mdin, rst):
                frozen[str(path.relative_to(output))] = digest(path)
    # Preserve diagnostic schema and the original physical Hamiltonian identity.
    cfg = dict(parent)
    cfg.update(
        windows=rows,
        topology=str(topology),
        temperature_K=300.0,
        parent_prepared=str(parent_path),
        parent_prepared_sha256=digest(parent_path),
        parent_frozen_input_evidence=parent["frozen_files_sha256"],
        targets_plan=plan,
        target_plan_sha256=digest(plan_path),
        validation=plan.get("validation", {}),
        frozen_files_sha256=frozen,
        external_files_sha256={
            str(topology): digest(topology),
            **plan["runtime_sha256"],
            **plan["source_manifest"],
        },
        temperature_gate_K=plan.get("temperature_gate_K", [150.0, 450.0]),
        production_horizon_ps=15.0,
        production_discard_once_ps=5.0,
        diagnostic_phase_ps=0.0,
        required_equilibration_after_diagnostic_ps=5.0,
        automatic_primary_analysis=False,
    )
    analysis = parent_path.parent / "analysis_request.json"
    shutil.copyfile(analysis, output / analysis.name)
    cfg["frozen_files_sha256"][analysis.name] = digest(output / analysis.name)
    prepared = output / "prepared.json"
    write_json(prepared, cfg)
    prepared.with_suffix(".sha256").write_text(digest(prepared) + "\n")
    return prepared
