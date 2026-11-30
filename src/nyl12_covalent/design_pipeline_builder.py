"""Bind a finite approved upstream cohort to concrete qualified downstream tools."""

from __future__ import annotations

import copy
import json
from pathlib import Path
from typing import Any

from .design_pipeline_manifest import digest, read_json, validate_plan, verify_hashes


def _receipt(
    path: Path,
    pins: dict[str, str],
    checks: dict[str, Any],
    outputs: list[Path],
    *,
    status_field: str = "status",
) -> dict[str, Any]:
    return {
        "receipt": str(path),
        "input_sha256": pins,
        "checks": checks,
        "status_field": status_field,
        "pending_values": ["pending", "running"],
        "artifact_fields": [],
        "artifact_paths": [str(p) for p in outputs],
    }


def _command(
    stage: dict[str, Any],
    argv: list[str],
    spec: dict[str, Any],
    case_id: str,
    name: str,
    seconds: int,
) -> None:
    stage["process_status"] = str(
        Path(spec["job_root"]) / case_id / name / "status.json"
    )
    stage.update(
        command=["/usr/bin/timeout", "--kill-after=30s", f"{seconds}s", *argv],
        cwd=spec["project_root"],
        timeout_seconds=30,
        execution_kind="tmux_launcher",
        tmux={
            "session": f"{spec['session_prefix']}_{case_id}_{name}",
            "output": str(Path(spec["job_root"]) / case_id / name),
            "environment": spec["environment"],
        },
    )
    if "finish_deadline_unix" in spec and name != "metrics":
        stage["finish_deadline_unix"] = (
            spec["amber_finish_deadline_unix"]
            if name == "amber" and "amber_finish_deadline_unix" in spec
            else spec["finish_deadline_unix"]
        )
        stage["launch_deadline_unix"] = spec["finish_deadline_unix"]


def build_plan(spec: dict[str, Any], output: Path) -> dict[str, Any]:
    """Create concrete automatic postprediction commands for an approved cohort.

    Args:
        spec: Explicit base plan, upstream stage manifests, per-case generic Amber
            configs, qualified native-scoring/final-metrics scripts and budgets.
            Upstream generation/selection remain bounded by the approved cohort;
            this constructor never samples sequences or requests MSAs.
        output: New immutable plan path.

    Returns:
        Complete validated stage plan. This function launches no scientific jobs.
    """
    if output.exists():
        raise FileExistsError(output)
    plan = copy.deepcopy(spec["base_plan"])
    verify_hashes(spec["source_sha256"])
    root = Path(spec["project_root"])
    worker = root / "src/nyl12_covalent/design_postprediction_amber.py"
    resolver = root / "scripts/run_design_pipeline_case.py"
    score = Path(spec["native_scoring_script"])
    collector = Path(spec["metrics_script"])
    for path in [worker, resolver, score, collector, Path(spec["python"])]:
        if str(path) not in spec["source_sha256"]:
            raise ValueError(f"Callback requires an explicit source pin: {path}")
    plan["input_sha256"].update(spec["source_sha256"])
    metrics = Path(spec["metrics_root"])
    final = metrics / "final_full_metrics.json"
    for index, case in enumerate(plan["cases"]):
        name = case["case_id"]
        cfg_path = Path(spec["case_configs"][name]["config"])
        cfg = read_json(cfg_path)
        if cfg["case"]["case"] != name:
            raise ValueError("Amber callback/case identity mismatch")
        verify_hashes(cfg["source_sha256"])
        pins = {**spec["source_sha256"], str(cfg_path): digest(cfg_path)}
        plan["input_sha256"].update(pins)
        work = Path(cfg["work"])
        resolved = cfg_path.with_suffix(".resolved.json")
        stages = case["stages"]
        canonical = work / "amber/canonical/canonical_mature_local.pdb"
        stages["canonicalization"] = _receipt(
            work / "case_ready.json",
            pins,
            {"native_accepted": True},
            [canonical, resolved],
            status_field="native_accepted",
        )
        _command(
            stages["canonicalization"],
            [
                spec["python"],
                str(resolver),
                "--worker",
                str(worker),
                "--template",
                str(cfg_path),
                "--resolved",
                str(resolved),
            ],
            spec,
            name,
            "prepare",
            spec["budgets"]["prepare_seconds"],
        )
        if "prepare_resource" in spec["case_configs"][name]:
            stages["canonicalization"]["resource_key"] = spec["case_configs"][name][
                "prepare_resource"
            ]
        process = work / "amber/relaxation/process_acceptance.json"
        stages["amber"] = _receipt(
            process,
            pins,
            {"status": "completed", "stage": "minimization"},
            [work / "amber/relaxation/minimization/min.out"],
        )
        _command(
            stages["amber"],
            [
                spec["python"],
                str(worker),
                "run",
                "--config",
                str(resolved),
                "--gpu",
                spec["case_configs"][name]["gpu"],
            ],
            spec,
            name,
            "amber",
            spec["budgets"]["amber_seconds"],
        )
        stages["amber"]["resource_key"] = spec["case_configs"][name]["gpu"]
        stages["amber"]["pending_matches"] = [
            {"status": "completed", "stage": "topology_preparation"}
        ]
        scientific = work / "scientific_acceptance.json"
        stages["endpoint_qc"] = _receipt(
            scientific,
            pins,
            {
                "native_accepted": True,
                "MD_launched": False,
                "force_converged": True,
                "chemical_after_accepted": True,
                "endpoint_assembly_accepted": True,
            },
            [work / "amber/relaxation/relaxed.pdb", scientific],
            status_field="native_accepted",
        )
        stages["endpoint_qc"]["process_status"] = stages["amber"]["process_status"]
        score_root = metrics / "native_ipsae2" / name
        stages["ipsae2"] = _receipt(
            score_root / "scores.json",
            pins,
            {"status": "completed"},
            [score_root / "scores.json"],
        )
        _command(
            stages["ipsae2"],
            [
                spec["python"],
                str(score),
                "--native-receipt",
                cfg.get("native_scoring_receipt", cfg["case"]["native_receipt"]),
                "--assessment",
                cfg["native_qc"],
                "--output",
                str(score_root),
            ],
            spec,
            name,
            "ipsae2",
            spec["budgets"]["scoring_seconds"],
        )
        if "prepare_resource" in spec["case_configs"][name]:
            stages["ipsae2"]["resource_key"] = spec["case_configs"][name][
                "prepare_resource"
            ]
        for stage_name in ["metrics", "inspection"]:
            stages[stage_name] = _receipt(
                final,
                pins,
                {},
                [final, metrics / "inspect_all_models.pml"],
            )
            stages[stage_name]["allowed_checks"] = {
                "status": ["completed", "completed_with_failures"]
            }
        stages["metrics"]["cohort_terminal_before"] = ["endpoint_qc", "ipsae2"]
        if index == 0:
            terminal_manifest = metrics / "terminal_case_manifest.json"
            stages["metrics"]["terminal_case_manifest"] = str(terminal_manifest)
            _command(
                stages["metrics"],
                [
                    spec["python"],
                    str(collector),
                    "--native-root",
                    spec["native_root"],
                    "--amber-root",
                    spec["amber_root"],
                    "--output",
                    str(metrics),
                    "--expected-cases",
                    str(len(plan["cases"])),
                    "--terminal-case-manifest",
                    str(terminal_manifest),
                    *spec.get("metrics_arguments", []),
                ],
                spec,
                name,
                "metrics",
                spec["budgets"]["metrics_seconds"],
            )
    collector_status = plan["cases"][0]["stages"]["metrics"]["process_status"]
    for case in plan["cases"]:
        for name in ("metrics", "inspection"):
            case["stages"][name]["process_status"] = collector_status
    validate_plan(plan)
    output.parent.mkdir(parents=True, exist_ok=True)
    with output.open("x") as stream:
        json.dump(plan, stream, indent=2, allow_nan=False)
        stream.write("\n")
    return plan


def resolve_native_config(template: Path, output: Path) -> dict[str, Any]:
    """Pin newly produced native inputs after the pipeline verifies native QC.

    This records runtime output hashes without modifying the approved template
    or guessing hashes before the prediction has run.
    """
    config = read_json(template)
    verify_hashes(config["source_sha256"])
    if "native_adapter" in config:
        from .design_native_adoption import materialize_native_adapter

        materialize_native_adapter(config)
    for raw in [
        config["native_qc"],
        config["case"]["native_receipt"],
        config["case"]["case_input"],
    ]:
        config["source_sha256"][str(Path(raw).resolve())] = digest(raw)
    with output.open("x") as stream:
        json.dump(config, stream, indent=2, allow_nan=False)
        stream.write("\n")
    return config
