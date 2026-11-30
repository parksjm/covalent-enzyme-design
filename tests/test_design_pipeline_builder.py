"""Verify concrete approved-cohort postprediction command construction."""

from __future__ import annotations

import copy
import json
from pathlib import Path
from typing import Any

import pytest

from nyl12_covalent.design_pipeline_builder import build_plan, resolve_native_config
from nyl12_covalent.design_pipeline_manifest import digest
from test_design_pipeline import fixture, write


def spec_fixture(tmp_path: Path) -> dict[str, Any]:
    _, base = fixture(tmp_path)
    worker = tmp_path / "src/nyl12_covalent/design_postprediction_amber.py"
    worker.parent.mkdir(parents=True)
    worker.write_text("qualified Amber worker")
    resolver = tmp_path / "scripts/run_design_pipeline_case.py"
    resolver.parent.mkdir()
    resolver.write_text("qualified config resolver")
    score, metrics, python = [
        tmp_path / name for name in ["native_case.py", "final_metrics.py", "python"]
    ]
    for path in [score, metrics, python]:
        path.write_text("qualified executable")
    pins = {str(p): digest(p) for p in [worker, resolver, score, metrics, python]}
    cfg = tmp_path / "case_config.json"
    write(
        cfg,
        {
            "case": {
                "case": "WT_seed_1",
                "native_receipt": str(tmp_path / "native.json"),
            },
            "native_qc": str(tmp_path / "assessment.json"),
            "work": str(tmp_path / "amber/WT_seed_1"),
            "source_sha256": pins,
        },
    )
    return {
        "base_plan": base,
        "source_sha256": pins,
        "project_root": str(tmp_path),
        "python": str(python),
        "native_scoring_script": str(score),
        "metrics_script": str(metrics),
        "case_configs": {"WT_seed_1": {"config": str(cfg), "gpu": "GPU-qualified"}},
        "metrics_root": str(tmp_path / "metrics"),
        "native_root": str(tmp_path / "native"),
        "amber_root": str(tmp_path / "amber"),
        "session_prefix": "approved",
        "job_root": str(tmp_path / "jobs"),
        "environment": {"OMP_NUM_THREADS": "1"},
        "budgets": {
            name: 60
            for name in [
                "prepare_seconds",
                "amber_seconds",
                "scoring_seconds",
                "metrics_seconds",
            ]
        },
    }


def test_future_plan_binds_real_callbacks_and_finite_tmux_budgets(
    tmp_path: Path,
) -> None:
    spec = spec_fixture(tmp_path)
    path = tmp_path / "automatic.json"
    plan = build_plan(spec, path)
    stages = plan["cases"][0]["stages"]
    assert json.loads(path.read_text()) == plan
    assert "--template" in stages["canonicalization"]["command"]
    assert "run" in stages["amber"]["command"]
    prepare_command = stages["canonicalization"]["command"]
    run_command = stages["amber"]["command"]
    resolved = prepare_command[prepare_command.index("--resolved") + 1]
    assert run_command[run_command.index("--config") + 1] == resolved
    assert "GPU-qualified" in stages["amber"]["command"]
    resolved_config = str(
        Path(spec["case_configs"]["WT_seed_1"]["config"]).with_suffix(".resolved.json")
    )
    assert resolved_config in stages["canonicalization"]["artifact_paths"]
    assert stages["amber"]["pending_matches"] == [
        {"status": "completed", "stage": "topology_preparation"}
    ]
    assert "--native-receipt" in stages["ipsae2"]["command"]
    assert "--native-root" in stages["metrics"]["command"]
    assert "--amber-root" in stages["metrics"]["command"]
    assert stages["metrics"]["cohort_terminal_before"] == ["endpoint_qc", "ipsae2"]
    assert stages["inspection"]["allowed_checks"]["status"] == [
        "completed",
        "completed_with_failures",
    ]
    for name in ["canonicalization", "amber", "ipsae2", "metrics"]:
        assert stages[name]["command"][:3] == [
            "/usr/bin/timeout",
            "--kill-after=30s",
            "60s",
        ]
        assert stages[name]["tmux"]["output"].startswith(spec["job_root"])
    assert stages["inspection"]["process_status"] == stages["metrics"]["process_status"]
    assert "command" not in stages["generation"]
    assert "command" not in stages["selection"]
    with pytest.raises(FileExistsError):
        build_plan(spec, path)


def test_builder_rejects_unpinned_callback_and_wrong_case(tmp_path: Path) -> None:
    spec = spec_fixture(tmp_path)
    invalid = copy.deepcopy(spec)
    invalid["source_sha256"].pop(spec["python"])
    with pytest.raises(ValueError, match="source pin"):
        build_plan(invalid, tmp_path / "invalid.json")
    path = Path(spec["case_configs"]["WT_seed_1"]["config"])
    cfg = json.loads(path.read_text())
    cfg["case"]["case"] = "unapproved_case"
    write(path, cfg)
    with pytest.raises(ValueError, match="identity mismatch"):
        build_plan(spec, tmp_path / "invalid.json")


def test_remote_engine_finish_and_local_output_drain_have_separate_budgets(
    tmp_path: Path,
) -> None:
    """The remote hard engine limit can precede local transfer/report completion."""
    spec = spec_fixture(tmp_path)
    spec.update(finish_deadline_unix=1000, amber_finish_deadline_unix=1300)
    spec["case_configs"]["WT_seed_1"]["prepare_resource"] = "violet:cpu_slot:0"
    plan = build_plan(spec, tmp_path / "deadline_plan.json")
    stages = plan["cases"][0]["stages"]
    assert stages["amber"]["finish_deadline_unix"] == 1300
    assert stages["amber"]["launch_deadline_unix"] == 1000
    assert stages["ipsae2"]["finish_deadline_unix"] == 1000
    assert (
        stages["canonicalization"]["resource_key"] == stages["ipsae2"]["resource_key"]
    )


def test_resolves_native_hashes_only_after_inputs_exist(tmp_path: Path) -> None:
    spec = spec_fixture(tmp_path)
    template = Path(spec["case_configs"]["WT_seed_1"]["config"])
    config = json.loads(template.read_text())
    config["case"]["case_input"] = str(tmp_path / "case_input.json")
    write(template, config)
    for path in [
        config["native_qc"],
        config["case"]["native_receipt"],
        config["case"]["case_input"],
    ]:
        Path(path).write_text("new native evidence")
    result = resolve_native_config(template, tmp_path / "resolved.json")
    assert result["source_sha256"][config["native_qc"]] == digest(config["native_qc"])
    assert config == json.loads(template.read_text())


def test_future_prepare_and_run_use_same_resolved_native_hash_contract(
    tmp_path: Path,
) -> None:
    spec = spec_fixture(tmp_path)
    template = Path(spec["case_configs"]["WT_seed_1"]["config"])
    config = json.loads(template.read_text())
    config["case"]["case_input"] = str(tmp_path / "case_input.json")
    write(template, config)
    for raw in [
        config["native_qc"],
        config["case"]["native_receipt"],
        config["case"]["case_input"],
    ]:
        Path(raw).write_text("completed native output")
    plan = build_plan(spec, tmp_path / "automatic.json")
    stages = plan["cases"][0]["stages"]
    prepare = stages["canonicalization"]["command"]
    run = stages["amber"]["command"]
    resolved = Path(prepare[prepare.index("--resolved") + 1])
    resolve_native_config(template, resolved)
    consumed = json.loads(Path(run[run.index("--config") + 1]).read_text())
    assert consumed["source_sha256"][config["native_qc"]] == digest(config["native_qc"])
    assert config["native_qc"] not in json.loads(template.read_text())["source_sha256"]


@pytest.mark.parametrize(
    "failed_field",
    [
        "force_converged",
        "chemical_after_accepted",
        "endpoint_assembly_accepted",
    ],
)
def test_endpoint_gate_rejects_independent_scientific_failure(
    tmp_path: Path,
    failed_field: str,
) -> None:
    """Real receipt artifacts pass only while all independent checks pass."""
    from nyl12_covalent.design_pipeline_manifest import inspect_receipt

    plan = build_plan(spec_fixture(tmp_path), tmp_path / "automatic.json")
    stage = plan["cases"][0]["stages"]["endpoint_qc"]
    receipt = Path(stage["receipt"])
    receipt.parent.mkdir(parents=True)
    relaxed = Path(stage["artifact_paths"][0])
    relaxed.parent.mkdir(parents=True)
    relaxed.write_text("accepted canonical heavy atoms")
    value = {
        "native_accepted": True,
        "MD_launched": False,
        "force_converged": True,
        "chemical_after_accepted": True,
        "endpoint_assembly_accepted": True,
    }
    write(receipt, value)
    assert inspect_receipt(stage) is not None
    value[failed_field] = False
    write(receipt, value)
    with pytest.raises(ValueError, match=failed_field):
        inspect_receipt(stage)
