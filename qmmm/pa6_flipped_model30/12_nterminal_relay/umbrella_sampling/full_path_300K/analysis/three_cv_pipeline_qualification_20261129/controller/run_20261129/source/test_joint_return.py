"""Check canonical configuration protection and exact multi-host assignment closure."""

from __future__ import annotations

import copy
import json
from pathlib import Path
import subprocess
from unittest.mock import Mock

import pytest

import joint_return_monitor as monitor
import joint_return_transport as transport
from nyl12_covalent.relay_umbrella_analysis_io import digest


def save(path: Path, value: dict) -> None:
    """Serialize one deterministic fixture JSON."""
    path.parent.mkdir(parents=True, exist_ok=True)
    path.write_text(json.dumps(value, sort_keys=True))


@pytest.fixture
def config(tmp_path: Path) -> dict:
    """Supply two hosts assigned disjoint labels from one unchanged native config."""
    cohort = tmp_path / "canonical"
    cohort.mkdir()
    (cohort / "source.mdin").write_text("immutable native Hamiltonian")
    for name in ("first", "second"):
        (cohort / name).mkdir()
    cfg = dict(
        physical_hamiltonian_sha256="Hamiltonian",
        temperature_K=300,
        bias_convention="no half",
        system={"qm": 98},
        atom_ids_1based={},
        tracked_protons_1based={},
        proton_policy="retain",
        path_3cv_A=[[0, 0, 0]],
        production_horizon_ps=15,
        production_discard_once_ps=5,
        frozen_files_sha256={"source.mdin": digest(cohort / "source.mdin")},
        topology="/local/topology",
        external_files_sha256={"/local/topology": "same topology"},
        windows=[
            dict(
                label=name,
                seed=f"{name}/seed.ncrst",
                bias={"q": 0},
                biased_cv_names=["q_acyl", "q_act", "q_del"],
                stages=[],
                validation={"expected_tracked_hydrogen_owners": [13916, 13905, 13905]},
            )
            for name in ("first", "second")
        ],
    )
    prepared = cohort / "prepared.json"
    save(prepared, cfg)
    frozen = tmp_path / "baseline"
    frozen.mkdir()
    save(
        frozen / "sources.json",
        {"states": [{"retained_frames": 10}], "config": {"reference": True}},
    )
    (frozen / "weights.npz").write_bytes(b"frozen weights")
    registry = tmp_path / "registry.json"
    save(
        registry,
        dict(
            expected_workers=2,
            cohorts=[
                dict(
                    prepared=str(prepared),
                    sha256=digest(prepared),
                    workers=2,
                    labels=["first", "second"],
                )
            ],
            baseline_sha256={
                name: digest(frozen / name) for name in ("sources.json", "weights.npz")
            },
        ),
    )
    gate = tmp_path / "gate.json"
    save(gate, {"native": {"passed": True}})
    deployments = []
    for index, label in enumerate(("first", "second")):
        remote = copy.deepcopy(cfg)
        remote["topology"] = "/remote/topology"
        remote["external_files_sha256"] = {"/remote/topology": "same topology"}
        snapshot = tmp_path / f"remote_{index}.json"
        save(snapshot, remote)
        deployments.append(
            dict(
                host=f"host{index}",
                ssh_args=[
                    "-o",
                    "StrictHostKeyChecking=yes",
                    "-o",
                    "UserKnownHostsFile=/explicit/known_hosts",
                ],
                local_prepared=str(prepared),
                remote_prepared="/remote/canonical/prepared.json",
                remote_snapshot=str(snapshot),
                remote_sha256=digest(snapshot),
                labels=[label],
                gates=[
                    dict(
                        path=str(gate),
                        sha256=digest(gate),
                        required_fields={"native.passed": True},
                    )
                ],
            )
        )
    return dict(
        registry=str(registry),
        frozen=str(frozen),
        baseline_scope={"histories": 1, "frames": 10},
        output=str(tmp_path / "run"),
        poll_seconds=300,
        deadline_hours=72,
        pinned_sha256={
            str(p): digest(p)
            for p in (registry, frozen / "sources.json", frozen / "weights.npz")
        },
        deployments=deployments,
        journal={"script": "logger", "log": "journal", "agent": "test"},
    )


def test_assignment_closure_and_native_identity(config: dict) -> None:
    """Remote paths may differ, but payloads and disjoint union must match exactly."""
    assert transport.validate_deployment(config)["expected_workers"] == 2
    assert monitor.validate_baseline(config, transport.validate_deployment(config)) == {
        "reference": True
    }
    for labels in (["first"], []):
        bad = copy.deepcopy(config)
        bad["deployments"][1]["labels"] = labels
        with pytest.raises(ValueError, match="Assignments"):
            transport.validate_deployment(bad)
    bad = copy.deepcopy(config)
    bad["deployments"].pop()
    with pytest.raises(ValueError, match="union"):
        transport.validate_deployment(bad)
    bad = copy.deepcopy(config)
    d = bad["deployments"][0]
    p = Path(d["remote_snapshot"])
    remote = transport.read(p)
    remote["temperature_K"] = 310
    save(p, remote)
    d["remote_sha256"] = digest(p)
    with pytest.raises(ValueError, match="scientific"):
        transport.validate_deployment(bad)


def test_mirror_never_targets_canonical_prepared(
    config: dict, monkeypatch: pytest.MonkeyPatch
) -> None:
    """Only assigned label trees are returned; prepared JSON cannot be overwritten."""
    prepared = Path(config["deployments"][0]["local_prepared"])
    before = prepared.read_bytes()
    monkeypatch.setattr(transport, "fetch_remote_config", lambda dep: None)
    calls = Mock()
    monkeypatch.setattr(transport.subprocess, "run", calls)
    transport.mirror(config)
    assert prepared.read_bytes() == before
    assert calls.call_count == 2
    for call, label in zip(calls.call_args_list, ("first", "second")):
        argv = call.args[0]
        assert argv[-1].endswith(f"/{label}/") and argv[-2].endswith(f"/{label}/")
        assert "--exclude=prepared.json" in argv and "--exclude=prepared.sha256" in argv
        assert "--delete" not in argv


def test_hash_gate_and_actual_payload_changes_fail(config: dict) -> None:
    """Pins and accepted predicates cannot be bypassed by locally valid JSON."""
    bad = copy.deepcopy(config)
    bad["deployments"][0]["gates"][0]["required_fields"]["native.passed"] = False
    with pytest.raises(ValueError, match="qualification"):
        transport.validate_deployment(bad)
    p = Path(config["deployments"][0]["local_prepared"]).parent / "source.mdin"
    p.write_text("altered")
    with pytest.raises(ValueError, match="Pinned"):
        transport.validate_deployment(config)


def test_remote_config_live_hash_failure(
    config: dict, monkeypatch: pytest.MonkeyPatch
) -> None:
    """Current remote bytes must match the accepted remote snapshot."""
    monkeypatch.setattr(
        transport.subprocess,
        "run",
        lambda *a, **kw: subprocess.CompletedProcess([], 0, stdout=b"changed"),
    )
    with pytest.raises(ValueError, match="Live remote"):
        transport.fetch_remote_config(config["deployments"][0])


@pytest.mark.parametrize("failed", [False, True])
def test_monitor_qualified_common_prefixes_and_failures(
    config: dict, monkeypatch: pytest.MonkeyPatch, failed: bool
) -> None:
    """Both checkpoints consume the canonical registry; terminal failures stop them."""
    path = Path(config["output"]).parent / "config.json"
    save(path, config)
    monkeypatch.setattr(monitor, "journal", lambda *args: None)
    monkeypatch.setattr(monitor, "mirror", lambda cfg: None)
    monkeypatch.setattr(monitor, "plans", lambda reg, ref: ["canonical workers"])
    monkeypatch.setattr(
        monitor,
        "inventories",
        lambda workers, ref: (
            [],
            [{"failed": True}] if failed else [],
            {"first": 15, "second": 15},
        ),
    )
    checkpoints = Mock()
    monkeypatch.setattr(monitor, "run_registry_checkpoint", checkpoints)
    if failed:
        with pytest.raises(ValueError, match="Terminal"):
            monitor.main(path)
        assert not checkpoints.called
    else:
        monitor.main(path)
        assert [call.args[-1] for call in checkpoints.call_args_list] == [10, 15]
        assert all(
            call.args[0] == Path(config["registry"])
            for call in checkpoints.call_args_list
        )
    status = transport.read(Path(config["output"]) / "monitor_status.json")
    assert status["status"] == ("failed" if failed else "completed")
