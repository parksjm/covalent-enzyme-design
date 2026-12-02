"""Execution safety and bounded progression tests for matched hydration workers."""

from __future__ import annotations

import json
from pathlib import Path

import numpy as np
import pytest

from nyl12_covalent.deacylation_hydration import digest
import nyl12_covalent.hydration_pair_native as native
import nyl12_covalent.hydration_pair_runtime as runtime


def test_release_guard_pins_every_source_parameter_and_actual_version(
    tmp_path: Path, monkeypatch: pytest.MonkeyPatch
) -> None:
    """A changed parameter, source or numerical dependency stops before launch."""
    engine, parameter, source = (
        tmp_path / name for name in ("sander", "C-H.skf", "source.py")
    )
    for path in (engine, parameter, source):
        path.write_text(path.name)
    manifest = dict(
        source_sha256={source.name: digest(source)},
        input_sha256={},
        engine=dict(path=str(engine), sha256=digest(engine)),
        parameters={str(parameter): digest(parameter)},
    )
    (tmp_path / "manifest.json").write_text(json.dumps(manifest))
    versions = {"numpy": "1.26.4", "ParmEd": "4.3.0", "scipy": "1.17.1"}
    monkeypatch.setattr(native.importlib.metadata, "version", versions.__getitem__)
    assert native.verify_release(tmp_path)["versions"] == versions
    for path in (source, engine, parameter):
        before = path.read_text()
        path.write_text("changed")
        with pytest.raises(ValueError, match="changed"):
            native.verify_release(tmp_path)
        path.write_text(before)
    versions["scipy"] = "unqualified"
    with pytest.raises(ValueError, match="dependencies"):
        native.verify_release(tmp_path)


def _worker(tmp_path: Path, monkeypatch: pytest.MonkeyPatch) -> tuple[Path, list]:
    branch = tmp_path / "retained_seed01"
    branch.mkdir()
    state = tmp_path / "states/retained"
    state.mkdir(parents=True)
    (state / "audit.json").write_text("{}")
    np.save(state / "active.npy", np.array([True]))
    (branch / "config.json").write_text(
        json.dumps(
            dict(
                state="retained",
                physical_core=12,
                max_wall_hours=48,
                preparation_mode="fresh",
            )
        )
    )
    records = []
    monkeypatch.setattr(runtime, "journal", lambda *args: records.append(args))
    monkeypatch.setattr(runtime, "verify_release", lambda root: {})
    monkeypatch.setattr(runtime.os, "sched_getaffinity", lambda pid: {12})
    monkeypatch.setattr(runtime, "AmberParm", lambda path: object())
    monkeypatch.setattr(runtime, "qualify_ledger", lambda *args: {})

    def execute(*args: object) -> Path:
        folder = branch / str(args[2])
        folder.mkdir()
        return folder

    monkeypatch.setattr(runtime, "execute", execute)
    return branch, records


def test_worker_has_finite_five_block_production_budget(
    tmp_path: Path, monkeypatch: pytest.MonkeyPatch
) -> None:
    branch, records = _worker(tmp_path, monkeypatch)
    monkeypatch.setattr(
        runtime, "validate_stage", lambda *args: dict(candidate_hold=False)
    )
    result = runtime.run(branch)
    assert result["accepted_production_ps"] == 25
    assert result["status"] == "completed" and not result["sampling_converged"]
    assert len(list(branch.glob("production_*"))) == 5
    assert any("Accepted" in item[2] for item in records)


def test_accepted_minimum_resumes_at_heating_and_requires_prior_gates(
    tmp_path: Path, monkeypatch: pytest.MonkeyPatch
) -> None:
    """Resume only accepted minimization; failed cold-start canaries are not adopted."""
    branch, _ = _worker(tmp_path, monkeypatch)
    cfg = json.loads((branch / "config.json").read_text())
    cfg["preparation_mode"] = "accepted_minimum"
    (branch / "config.json").write_text(json.dumps(cfg))
    inherited = branch / "inherited/min"
    inherited.mkdir(parents=True)
    (inherited / "scientific_acceptance.json").write_text(
        json.dumps(dict(chemical_retention_accepted=True, process_accepted=True))
    )
    ledger = branch / "inherited/native_ledger_component_audit.json"
    ledger.write_text(json.dumps(dict(passed=False)))
    monkeypatch.setattr(
        runtime, "validate_stage", lambda *args: dict(candidate_hold=False)
    )
    with pytest.raises(ValueError, match="Inherited"):
        runtime.run(branch)
    assert not (branch / "heat").exists()
    ledger.write_text(json.dumps(dict(passed=True)))
    result = runtime.run(branch)
    assert result["status"] == "completed" and (branch / "heat").is_dir()
    assert not (branch / "min").exists() and not (branch / "canary").exists()


def test_worker_holds_candidate_and_does_not_launch_production(
    tmp_path: Path, monkeypatch: pytest.MonkeyPatch
) -> None:
    branch, _ = _worker(tmp_path, monkeypatch)
    monkeypatch.setattr(
        runtime, "validate_stage", lambda *args: dict(candidate_hold=True)
    )
    result = runtime.run(branch)
    assert result["status"] == "candidate_hold"
    assert not list(branch.glob("production_*"))


def test_native_scientific_failure_stops_and_retains_failed_state(
    tmp_path: Path, monkeypatch: pytest.MonkeyPatch
) -> None:
    branch, records = _worker(tmp_path, monkeypatch)

    def reject(*args: object) -> dict:
        raise ValueError("native SCC unresolved")

    monkeypatch.setattr(runtime, "validate_stage", reject)
    with pytest.raises(ValueError, match="SCC"):
        runtime.run(branch)
    status = json.loads((branch / "native_state.json").read_text())
    assert status["status"] == "failed" and "SCC" in status["error"]
    assert not list(branch.glob("production_*"))
    assert any("STOPPED" in item[2] for item in records)


def test_wrong_cpu_affinity_stops_before_native_engine(
    tmp_path: Path, monkeypatch: pytest.MonkeyPatch
) -> None:
    branch, _ = _worker(tmp_path, monkeypatch)
    monkeypatch.setattr(runtime.os, "sched_getaffinity", lambda pid: {0, 1})
    with pytest.raises(ValueError, match="approved physical core"):
        runtime.run(branch)


def test_native_ledger_relocation_gate_rejects_energy_change(
    tmp_path: Path, monkeypatch: pytest.MonkeyPatch
) -> None:
    branch = tmp_path / "removed_seed01"
    branch.mkdir()
    state = tmp_path / "removed"
    state.mkdir()
    (state / "audit.json").write_text(
        json.dumps(dict(state="removed", partition=dict(links=[[1, 2]])))
    )
    energies = iter((-1234.0, -1233.9))

    def execute(*args: object, **kwargs: object) -> Path:
        folder = branch / str(args[2])
        folder.mkdir()
        (folder / "run.mdout").write_text("native")
        return folder

    monkeypatch.setattr(runtime, "execute", execute)
    monkeypatch.setattr(runtime, "native_electronic", lambda *args: {})
    monkeypatch.setattr(
        runtime, "minimization_energy", lambda text: (next(energies), 0.0, 0.0)
    )
    monkeypatch.setattr(runtime, "journal", lambda *args: None)
    with pytest.raises(ValueError, match="ledger location"):
        runtime.qualify_ledger(tmp_path, branch, state, 1e20)
    assert not (branch / "native_ledger_acceptance.json").exists()
