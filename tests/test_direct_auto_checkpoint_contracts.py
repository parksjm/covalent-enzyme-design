"""Scientific checkpoint gates reject missing histories and corrupt payloads."""

from __future__ import annotations

import importlib.util
import json
from pathlib import Path
from typing import Any

import pytest

MODULE = (
    Path(__file__).resolve().parents[1]
    / "analysis/direct_auto_checkpoints_20261202/release01/contracts.py"
)
spec = importlib.util.spec_from_file_location("direct_auto_contracts", MODULE)
assert spec is not None and spec.loader is not None
contracts = importlib.util.module_from_spec(spec)
spec.loader.exec_module(contracts)


@pytest.fixture
def cohort(tmp_path: Path, monkeypatch: pytest.MonkeyPatch) -> dict[str, Any]:
    """Build63 complete histories with six accepted continuation blocks each."""
    campaign = tmp_path / "campaign"
    control = campaign / "isolated100"
    monkeypatch.setattr(contracts, "CAMPAIGN", campaign)
    monkeypatch.setattr(contracts, "CONTROL", control)
    stages = []
    for window in range(63):
        for block in range(7, 13):
            label = f"window_{window:03d}"
            stage_label = f"03_production_block_{block:02d}_5ps"
            stage = campaign / label / stage_label
            stage.mkdir(parents=True)
            (stage / "continuation_status.json").write_text('{"status":"accepted"}')
            aug = (
                campaign
                / "analysis/fixed_burnin_20261126/augmented"
                / label
                / stage_label
            )
            aug.mkdir(parents=True)
            (aug / "augmentation.json").write_text("{}")
            stages.append(
                dict(window=label, label=stage_label, block=block, stage=str(stage))
            )
    return dict(stages=stages)


def test_all63_required(cohort: dict[str, Any]) -> None:
    """A complete accepted63-history cohort is eligible for strict export."""
    assert contracts.ready(60, cohort)
    cohort["stages"].pop()
    with pytest.raises(ValueError, match="exactly63"):
        contracts.ready(60, cohort)


@pytest.mark.parametrize("status", ["running", "failed", "unknown"])
def test_running_waits_failed_stops(cohort: dict[str, Any], status: str) -> None:
    """An incomplete native stage waits; failures cannot advance."""
    marker = Path(cohort["stages"][-1]["stage"]) / "continuation_status.json"
    marker.write_text(json.dumps(dict(status=status)))
    if status == "running":
        assert not contracts.ready(60, cohort)
    else:
        with pytest.raises(ValueError, match="Failed native"):
            contracts.ready(60, cohort)


def test_export_missing_or_failed_cannot_advance(cohort: dict[str, Any]) -> None:
    """Native completion alone never substitutes for coordinate export acceptance."""
    row = cohort["stages"][-1]
    stage = Path(row["stage"])
    (stage / "postprocess.json").write_text('{"status":"failed"}')
    with pytest.raises(ValueError, match="postprocessing"):
        contracts.ready(60, cohort)
    (stage / "postprocess.json").write_text('{"status":"completed"}')
    aug = (
        contracts.CAMPAIGN
        / "analysis/fixed_burnin_20261126/augmented"
        / row["window"]
        / row["label"]
        / "augmentation.json"
    )
    aug.unlink()
    assert not contracts.ready(60, cohort)


def test_stage_identity_not_directory_name(cohort: dict[str, Any]) -> None:
    """An alternate native path cannot masquerade as the pinned stage."""
    cohort["stages"][0]["stage"] += "_other"
    with pytest.raises(ValueError, match="mapping differs"):
        contracts.ready(60, cohort)


@pytest.mark.parametrize("horizon", [55, 61, 105])
def test_undeclared_horizon_rejected(horizon: int) -> None:
    """Only the explicitly authorized prospective checkpoint sequence is eligible."""
    with pytest.raises(ValueError, match="Explicit horizon"):
        contracts.ready(horizon, dict(stages=[]))


def test_payload_closure_hash_and_acceptance(tmp_path: Path) -> None:
    """Corruption or an unapproved file invalidates compact native evidence."""
    for name in ["metadata.json", "values.npz", "parity_point.json"]:
        (tmp_path / name).write_text("{}")
    contracts.write(
        tmp_path / "export_acceptance.json",
        dict(native_validation_passed=True, histories=63, horizon_ps=60),
    )
    manifest = {
        n: contracts.digest(tmp_path / n)
        for n in [
            "metadata.json",
            "values.npz",
            "parity_point.json",
            "export_acceptance.json",
        ]
    }
    contracts.write(tmp_path / "manifest.json", manifest)
    assert contracts.verify_bundle(tmp_path) == manifest
    (tmp_path / "values.npz").write_text("corrupt")
    with pytest.raises(ValueError, match="changed"):
        contracts.verify_bundle(tmp_path)
    manifest["extra"] = "sha"
    contracts.write(tmp_path / "manifest.json", manifest)
    with pytest.raises(ValueError, match="closure"):
        contracts.verify_bundle(tmp_path)


def test_source_closure_rejects_mutation(
    tmp_path: Path, monkeypatch: pytest.MonkeyPatch
) -> None:
    """A frozen module alteration fails before analysis or export."""
    monkeypatch.setattr(contracts, "BASE", tmp_path)
    (tmp_path / "module.py").write_text("original")
    pins = {"module.py": contracts.digest(tmp_path / "module.py")}
    contracts.write(tmp_path / "source_pins.json", pins)
    assert contracts.verify_release() == pins
    (tmp_path / "module.py").write_text("modified")
    with pytest.raises(ValueError, match="Frozen source changed"):
        contracts.verify_release()


def test_plan_pin_and_runtime_source_identities(tmp_path: Path) -> None:
    """Native plans, parent plans and runtime snapshots must remain pinned."""
    control = tmp_path / "isolated"
    control.mkdir()
    parent = tmp_path / "parent.json"
    parent.write_text("{}")
    native_source = tmp_path / "native.py"
    native_source.write_text("qualified")
    plan = dict(
        parent_plan=str(parent),
        parent_plan_sha256=contracts.digest(parent),
        control_dir=str(control),
        augmentation_root=str(control / "augmented"),
        source_sha256={str(native_source): contracts.digest(native_source)},
    )
    contracts.write(control / "plan.json", plan)
    (control / "plan.sha256").write_text(contracts.digest(control / "plan.json"))
    assert contracts.plan_contract(control) == plan
    native_source.write_text("modified")
    with pytest.raises(ValueError, match="native source"):
        contracts.plan_contract(control)
    parent.write_text("modified")
    with pytest.raises(ValueError, match="Parent60"):
        contracts.plan_contract(control)
    (control / "plan.json").write_text("{}")
    with pytest.raises(ValueError, match="Native100"):
        contracts.plan_contract(control)


def test_missing_native_stage_waits(cohort: dict[str, Any]) -> None:
    """A history without an acceptance receipt cannot advance."""
    (Path(cohort["stages"][-1]["stage"]) / "continuation_status.json").unlink()
    assert not contracts.ready(60, cohort)


def test_isolated65_requires_all63_new_native_exports(cohort: dict[str, Any]) -> None:
    """New native paths remain separate and every new history is mandatory."""
    for index in range(63):
        label = f"window_{index:03d}"
        stage_label = "03_production_block_13_5ps"
        stage = contracts.CONTROL / "native" / label / stage_label
        stage.mkdir(parents=True)
        (stage / "continuation_status.json").write_text('{"status":"accepted"}')
        augmented = contracts.CONTROL / "augmented" / label / stage_label
        augmented.mkdir(parents=True)
        (augmented / "augmentation.json").write_text("{}")
        cohort["stages"].append(
            dict(window=label, label=stage_label, block=13, stage=str(stage))
        )
    assert contracts.ready(65, cohort)
    row = cohort["stages"][-1]
    (Path(row["stage"]) / "continuation_status.json").unlink()
    assert not contracts.ready(65, cohort)
    row["stage"] = str(contracts.CAMPAIGN / row["window"] / row["label"])
    with pytest.raises(ValueError, match="mapping differs"):
        contracts.ready(65, cohort)
