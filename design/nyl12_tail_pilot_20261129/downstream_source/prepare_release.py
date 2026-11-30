"""Freeze concrete callbacks for the authorized native tail-pilot cohort."""

from __future__ import annotations

import argparse
import copy
from datetime import datetime
import json
from pathlib import Path
import sys
import time
from typing import Any

ROOT = next(
    p for p in Path(__file__).resolve().parents if (p / "pyproject.toml").exists()
)
sys.path.insert(0, str(ROOT / "src"))
from nyl12_covalent.design_pipeline_builder import build_plan  # noqa: E402
from nyl12_covalent.design_pipeline_manifest import (  # noqa: E402
    STAGES,
    digest,
    read_json,
    verify_hashes,
)

from release_inputs import freeze_inputs  # noqa: E402


def save(path: Path, value: Any) -> None:
    """Create one immutable release artifact."""
    path.parent.mkdir(parents=True, exist_ok=True)
    with path.open("x") as stream:
        json.dump(value, stream, indent=2, allow_nan=False)
        stream.write("\n")


def receipt(
    path: Path,
    checks: dict[str, Any],
    pins: dict[str, str],
    artifacts: list[str],
    status: str,
) -> dict[str, Any]:
    """Declare an exact finite-cohort native evidence adoption gate."""
    return dict(
        receipt=str(path),
        checks=checks,
        input_sha256=pins,
        artifact_paths=artifacts,
        artifact_fields=[],
        status_field=status,
        pending_values=[None, "running", "pending"],
    )


def prepare(
    upstream_path: Path, output: Path, remote_path: Path, guards_path: Path
) -> Path:
    """Build all source-pinned downstream callbacks without launching any engine.

    Args:
        upstream_path: Frozen, authorized finite upstream cohort manifest.
        output: New downstream release directory, rejected if it exists.
        remote_path: Qualified minimizer options with explicit remote transport.
        guards_path: Mapping each physical Amber UUID to its SSH native CUDA guard.

    Returns:
        Immutable automatic pipeline plan path.
    """
    upstream, remote, guards = map(read_json, (upstream_path, remote_path, guards_path))
    if (
        upstream["authorized"] is not True
        or len(upstream["cases"]) != upstream["max_models"]
    ):
        raise ValueError("Explicit finite upstream authorization required")
    verify_hashes(upstream["source_sha256"])
    native_gate = (
        ROOT
        / "design/nyl12_tail_pilot_20261129/remote_qualification_attempt03/native_acceptance.json"
    )
    if read_json(native_gate)["accepted"] is not True:
        raise ValueError("Qualified remote native Amber acceptance required")
    output.mkdir(parents=True, exist_ok=False)
    frozen, protocol, external, graph, chemical, records = freeze_inputs(
        ROOT, output, upstream, remote, remote_path, guards_path, Path(__file__).parent
    )
    names = [row["identity"] for row in upstream["cases"]]
    selection = output / "selection.json"
    save(selection, dict(approved=True, case_ids=names, target_phi_sign=1))
    metadata = []
    all_pins = {
        str(path.resolve()): digest(path) for path in [*frozen.rglob("*.py"), *external]
    }
    for spec in guards.values():
        verify_hashes(spec["input_sha256"])
        all_pins.update(spec["input_sha256"])
    protocol["input_sha256"] = {
        str(path.resolve()): digest(path) for path in [*external, graph]
    }
    save(output / "protocol.json", protocol)
    base_pins = {
        str(path): digest(path)
        for path in (
            upstream_path,
            selection,
            Path(upstream["accepted_generation"]),
            native_gate,
        )
    }
    cases, configs = [], {}
    gpu_ids = list(guards)
    if len(gpu_ids) != 2:
        raise ValueError("This authorization requires exactly two named Amber GPUs")
    for index, row in enumerate(upstream["cases"]):
        name, candidate = row["identity"], row["candidate"]
        attrs = records[candidate]
        metadata.append(
            {**attrs, "case_id": name, "candidate": candidate, "seed": row["seed"]}
        )
        adapter_root = output / "native_adapters" / name
        case_input = adapter_root / "case_input.json"
        case = dict(
            case=name,
            candidate=candidate,
            seed=row["seed"],
            case_input=str(case_input),
            native_receipt=str(adapter_root / "native.json"),
        )
        save(
            case_input,
            {
                **case,
                "sequences": {
                    "alpha": attrs["alpha_sequence"],
                    "beta": attrs["beta_sequence"],
                },
            },
        )
        gpu = gpu_ids[index % 2]
        options = copy.deepcopy(remote)
        options["remote_amber"]["finish_deadline_unix"] = datetime.fromisoformat(
            "2026-11-30T12:19:50+00:00"
        ).timestamp()
        options["remote_amber"].update(
            gpu_uuid=gpu,
            session=f"tail_{name}",
            base=str(Path(remote["remote_amber"]["base"]) / name),
        )
        cfg = dict(
            native_scoring_receipt=row["native_prediction"],
            Amber_authorized=True,
            MD_authorized=False,
            case=case,
            native_adapter={
                "native_receipt": row["native_prediction"],
                "input": str(Path(row["work"]).parents[1] / "inputs" / f"{name}.yaml"),
                "ligand_graph_manifest": str(graph),
            },
            native_qc=row["assessment"],
            protocol=protocol,
            work=str(output / "amber" / name),
            qualified_source_root=str(frozen / "src/nyl12_covalent"),
            qualified_minimizer=str(
                frozen / "src/nyl12_covalent/remote_amber_transport.py"
            ),
            chemical_gate=str(chemical),
            source_sha256={**all_pins, str(case_input): digest(case_input)},
            gpu_runtime=guards[gpu],
            minimizer_options=options,
        )
        cfg_path = output / "configs" / f"{name}.json"
        save(cfg_path, cfg)
        configs[name] = {
            "config": str(cfg_path),
            "gpu": gpu,
            "prepare_resource": f"violet:cpu_slot:{index % 2}",
        }
        generation = receipt(
            Path(upstream["accepted_generation"]),
            {"accepted": True},
            base_pins,
            [upstream["source_pool"]],
            "accepted",
        )
        selected = receipt(
            selection,
            {"approved": True, "case_ids": names},
            base_pins,
            [str(selection)],
            "approved",
        )
        stages = {stage: copy.deepcopy(selected) for stage in STAGES}
        stages.update(generation=generation, selection=selected)
        cif = (
            Path(row["work"])
            / "runs"
            / f"boltz_results_{name}"
            / "predictions"
            / name
            / f"{name}_model_0.cif"
        )
        stages["prediction"] = receipt(
            Path(row["dispatch_process"]),
            {"exit_status": 0},
            base_pins,
            [row["native_prediction"], str(cif)],
            "exit_status",
        )
        stages["native_qc"] = receipt(
            Path(row["assessment"]),
            {"physically_accepted": True},
            base_pins,
            [row["assessment"]],
            "physically_accepted",
        )
        stages["native_qc"]["checks"] = {
            "physically_accepted": True,
            "chemical_QC_accepted": True,
            "candidate": candidate,
            "actual_seed": row["seed"],
        }
        cases.append(
            dict(case_id=name, candidate=candidate, seed=row["seed"], stages=stages)
        )
    cohort = output / "cohort_metadata.json"
    l235 = {}
    for profile in ("L235_only", "combined"):
        members = [r for r in records.values() if profile in r["profile_ids"]]
        changed = sum(
            r["beta_sequence"][2] != records["WT"]["beta_sequence"][2] for r in members
        )
        l235[profile] = {
            "distinct_genotypes": len(members),
            "L235_mutated": changed,
            "L235_retained": len(members) - changed,
        }
    save(
        cohort,
        {
            "cases": metadata,
            "generation_observations": {
                "L235_recovery": l235,
                "interpretation": "Observed generative recovery only; a release permitting L235 variation does not test an L235 intervention when the sampled residue remains wild type.",
            },
        },
    )
    source_parents = output / "source_parents.json"
    save(
        source_parents,
        {
            key: (None if key == "WT" else value["source_parent"])
            for key, value in records.items()
        },
    )
    parent_manifest = (
        ROOT / "design/nyl12_tail_pilot_20261129/generation_preparation/manifest.json"
    )
    parent_input = output / "parent_templates.json"
    parent_templates = read_json(parent_manifest)["baseline"]["templates"]
    save(
        parent_input,
        {
            "templates": parent_templates,
            "source_manifest": str(parent_manifest),
            "source_manifest_sha256": digest(parent_manifest),
        },
    )
    base = dict(
        schema_version=1,
        approved_for_execution=True,
        target_phi_sign=1,
        md_authorized=False,
        authorized_case_ids=names,
        max_cases=len(names),
        max_seconds=max(
            1,
            datetime.fromisoformat("2026-11-30T12:30:00+00:00").timestamp()
            - time.time(),
        ),
        input_sha256=base_pins,
        journal_command=[
            str(ROOT / ".venv/bin/python"),
            str(ROOT / "scripts/record_agent_action.py"),
            "--log",
            str(ROOT / "output_agent_actions/20261021.jsonl"),
            "--agent",
            "tail_downstream98",
        ],
        permission_mode="escalated",
        cases=cases,
    )
    callback_paths = [
        frozen / "src/nyl12_covalent/design_postprediction_amber.py",
        frozen / "scripts/run_design_pipeline_case.py",
        frozen / "metrics/native_case.py",
        frozen / "metrics/final_metrics.py",
        ROOT / ".venv/bin/python",
    ]
    callback_pins = {str(path): digest(path) for path in callback_paths}
    callback_pins.update(
        {str(path): digest(path) for path in (cohort, source_parents, parent_input)}
    )
    spec = dict(
        amber_finish_deadline_unix=datetime.fromisoformat(
            "2026-11-30T12:24:30+00:00"
        ).timestamp(),
        finish_deadline_unix=datetime.fromisoformat(
            "2026-11-30T12:19:30+00:00"
        ).timestamp(),
        base_plan=base,
        source_sha256=callback_pins,
        project_root=str(frozen),
        python=str(ROOT / ".venv/bin/python"),
        native_scoring_script=str(frozen / "metrics/native_case.py"),
        metrics_script=str(frozen / "metrics/final_metrics.py"),
        case_configs=configs,
        metrics_root=str(output / "metrics"),
        native_root=str(Path(upstream["cases"][0]["work"]).parent),
        amber_root=str(output / "amber"),
        session_prefix="tail98",
        job_root=str(output / "jobs"),
        environment={
            "CUDA_VISIBLE_DEVICES": "",
            "PYTHONPATH": str(frozen / "src"),
            "NYL12_QUALIFIED_CALLBACK_ROOT": str(frozen),
            "OMP_NUM_THREADS": "1",
            "OPENBLAS_NUM_THREADS": "1",
            "MKL_NUM_THREADS": "1",
            "NUMEXPR_NUM_THREADS": "1",
        },
        budgets={
            "prepare_seconds": 900,
            "amber_seconds": 3600,
            "scoring_seconds": 900,
            "metrics_seconds": 3600,
        },
        metrics_arguments=[
            "--cohort-manifest",
            str(cohort),
            "--parent-manifest",
            str(parent_input),
            "--source-parents",
            str(source_parents),
        ],
    )
    save(output / "builder_spec.json", spec)
    return_path = output / "plan.json"
    build_plan(spec, return_path)
    save(
        output / "source_manifest.json",
        {"source_sha256": all_pins, "plan_sha256": digest(return_path)},
    )
    return return_path


def main() -> None:
    """Prepare only; execution remains gated by native remote compatibility proof."""
    parser = argparse.ArgumentParser(description=__doc__)
    for name in ("upstream", "output", "remote-options", "gpu-guards"):
        parser.add_argument(f"--{name}", type=Path, required=True)
    args = parser.parse_args()
    prepare(
        args.upstream.resolve(),
        args.output.resolve(),
        args.remote_options.resolve(),
        args.gpu_guards.resolve(),
    )


if __name__ == "__main__":
    main()
