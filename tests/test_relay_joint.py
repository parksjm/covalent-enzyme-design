"""Exercise joint native preparation, stage bias identity, and explicit failures."""

from __future__ import annotations

import json
from pathlib import Path

import numpy as np
import pytest
import test_relay_targeted as fixtures
from test_relay_targeted import plan as plan

from nyl12_covalent import relay_joint_prepare as prepare
from nyl12_covalent import relay_joint_runtime as runtime
from nyl12_covalent.neb_umbrella_campaign import digest
from nyl12_covalent.relay_targeted import verify_target


def joint_plan(path: Path) -> Path:
    """Adapt the established immutable parent fixture to a measured joint seed."""
    data = json.loads(path.read_text())
    target = data["targets"][0]
    target.pop("k")
    target.update(
        feature_names=["q_acyl", "q_act", "q_del"],
        centers_A=[-0.5, 0.0, -1.15],
        source_features_A=[-0.8, -0.9, -1.0],
        force_constants=[25.0, 50.0, 25.0],
        source_lineage={"hg1_owner": 13916},
    )
    data["output"] = str(path.parent / "joint_controls")
    path.write_text(json.dumps(data))
    return path


def prepared_joint(path: Path) -> Path:
    """Prepare one fixture with the production validator and native builder."""
    return prepare.prepare_reviewed_targets(
        joint_plan(path), "joint_controls", prepare.validate_joint_targets
    )


def test_native_joint_inputs_and_stage_budget(plan: Path) -> None:
    """All3unique records and preserved native controls have exact planned budgets."""
    result = prepared_joint(plan)
    cfg = verify_target(result, digest(result))
    row = cfg["windows"][0]
    assert cfg["production_discard_once_ps"] == 5
    assert cfg["production_horizon_ps"] == 15
    assert cfg["physical_hamiltonian_sha256"] == "parent Hamiltonian"
    assert str(plan.parent / "prepared.json") not in cfg["external_files_sha256"]
    previous = np.array([-0.8, -0.9, -1.0])
    k = np.array([25.0, 50.0, 25.0])
    for index, spec in enumerate(row["stages"]):
        center = np.array(spec["bias"]["centers_A"])
        assert np.sum(k * (center - previous) ** 2) <= 2 + 1e-10
        previous = center
        mdin = (result.parent / spec["input"]).read_text()
        rst = (result.parent / spec["input"]).with_name("umbrella.RST").read_text()
        assert rst.count("&rst") == 3
        assert rst.count("rk2=50") == rst.count("rk3=50") == 1
        assert rst.count("rk2=25") == rst.count("rk3=25") == 2
        assert "qmcharge=-2" in mdin and "dftb_telec=0.0" in mdin
        assert ("tempi=300.0" in mdin) == (index == 0)
    assert sum(s["steps"] for s in row["stages"] if s["pmf_included"]) == 30000
    assert (
        sum(s["sampling_role"] == "equilibration_1ps_excluded" for s in row["stages"])
        == 5
    )
    with pytest.raises(FileExistsError):
        prepare.prepare_reviewed_targets(
            plan, "joint_controls", prepare.validate_joint_targets
        )
    (result.parent / row["seed"]).write_text("changed")
    with pytest.raises(ValueError, match="Pinned file"):
        verify_target(result, digest(result))


@pytest.mark.parametrize(
    "update",
    [
        {"feature_names": ["q_acyl", "q_act"]},
        {"force_constants": [25.0, 25.0, 25.0]},
        {"source_features_A": [0.0, 0.0]},
        {"source_lineage": {"hg1_owner": 19929}},
        {"label": "../escape"},
        {"initial_ig": -1},
        {"source_restart_sha256": "bad"},
    ],
)
def test_joint_rejects_invalid_plan_before_mutation(plan: Path, update: dict) -> None:
    """Invalid scientific/provenance inputs fail before target folder creation."""
    data = json.loads(joint_plan(plan).read_text())
    data["targets"][0].update(update)
    plan.write_text(json.dumps(data))
    with pytest.raises(ValueError):
        prepare.prepare_reviewed_targets(
            plan, "joint_controls", prepare.validate_joint_targets
        )
    assert not Path(data["output"]).exists()


def test_joint_empty_nonfinite_and_runtime_failure(
    plan: Path, monkeypatch: pytest.MonkeyPatch
) -> None:
    """Unaccepted diagnostics terminate explicitly and retain the failed attempt."""
    with pytest.raises(ValueError):
        prepare.validate_joint_targets([])
    with pytest.raises(ValueError):
        prepare.stage_schedule(
            {"source_features_A": [float("nan"), 0, 0], "centers_A": [0, 0, 0]}
        )
    result = prepared_joint(plan)
    monkeypatch.setattr(fixtures, "runtime", runtime)
    fixtures._fake_runtime(monkeypatch)
    with pytest.raises(ValueError, match="protocol"):
        runtime.run_reviewed_target(result, "cross021", digest(result), 2)
    with pytest.raises(ValueError, match="exactly one"):
        runtime.run_reviewed_target(result, "absent", digest(result), 1)
    monkeypatch.setattr(runtime, "ensure_diagnostics", lambda *args: False)
    with pytest.raises(ValueError, match="parity"):
        runtime.run_reviewed_target(result, "cross021", digest(result), 1)
    status = json.loads((result.parent / "cross021/window_status.json").read_text())
    assert status["status"] == "failed" and "parity" in status["error"]


def test_joint_runtime_stage_identity_and_retained_inputs(
    plan: Path, monkeypatch: pytest.MonkeyPatch
) -> None:
    """Every native stage uses the declared3CV bias and retained restart chain."""
    result = prepared_joint(plan)
    monkeypatch.setattr(fixtures, "runtime", runtime)
    checkpoint, diagnostics = fixtures._fake_runtime(monkeypatch)
    runtime.run_reviewed_target(result, "cross021", digest(result), 1)
    cfg = json.loads(result.read_text())
    row = cfg["windows"][0]
    status = json.loads((result.parent / "cross021/window_status.json").read_text())
    assert status["status"] == "completed" and status["production_ps"] == 15
    assert checkpoint.call_count == diagnostics.call_count == len(row["stages"])
    for call, spec in zip(diagnostics.call_args_list, row["stages"]):
        assert call.args[1]["bias"] == spec["bias"]
        identity = json.loads((call.args[2] / "input_identity.json").read_text())
        assert identity["seed"] == spec["seed"]
        assert identity["environment"] == cfg["targets_plan"]["environment"]
    with pytest.raises(FileExistsError):
        runtime.run_reviewed_target(result, "cross021", digest(result), 1)


def test_portable_retarget_preserves_science_and_pins_source_snapshot(
    plan: Path,
) -> None:
    """Only explicit root/source metadata changes; immutable MD payloads keep hashes."""
    from nyl12_covalent.relay_joint_portability import retarget_prepared

    prepared = prepared_joint(plan)
    before = json.loads(prepared.read_text())
    before_hash = digest(prepared)
    snapshot = plan.parent / "frozen_source.py"
    snapshot.write_text("retained source")
    output = plan.parent / "remote_deployment/prepared.json"
    result = retarget_prepared(
        prepared,
        output,
        plan.parent,
        Path("/remote/project"),
        {str(snapshot): digest(snapshot)},
    )
    remote = json.loads(result.read_text())
    assert digest(prepared) == before_hash
    assert remote["frozen_files_sha256"] == before["frozen_files_sha256"]
    assert (
        remote["physical_hamiltonian_sha256"] == before["physical_hamiltonian_sha256"]
    )
    assert remote["topology"] == "/remote/project/system.prmtop"
    assert remote["deployment_provenance"]["source_prepared_sha256"] == before_hash
    assert remote["deployment_provenance"]["native_payload_bytes_changed"] is False
    assert remote["targets_plan"]["source_manifest"] == {
        "/remote/project/frozen_source.py": digest(snapshot)
    }
    assert "/remote/project/code.py" not in remote["external_files_sha256"]
    assert result.with_suffix(".sha256").read_text().strip() == digest(result)
    assert remote["target_plan_sha256"] == digest(
        result.with_name("deployment_plan.json")
    )
    with pytest.raises(FileExistsError):
        retarget_prepared(
            prepared,
            output,
            plan.parent,
            Path("/remote/project"),
            {str(snapshot): digest(snapshot)},
        )
    with pytest.raises(ValueError):
        retarget_prepared(
            prepared,
            plan.parent / "bad/prepared.json",
            plan.parent,
            plan.parent,
            {str(snapshot): digest(snapshot)},
        )
    with pytest.raises(ValueError):
        retarget_prepared(
            prepared,
            plan.parent / "bad/prepared.json",
            plan.parent,
            Path("/remote/project"),
            {str(snapshot): "bad"},
        )
