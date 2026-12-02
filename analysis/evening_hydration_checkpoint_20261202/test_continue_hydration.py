"""Check parent qualification and five-block unchanged continuation orchestration."""

import importlib.util
import json
from pathlib import Path
from types import SimpleNamespace
import sys

import pytest

SPEC = importlib.util.spec_from_file_location(
    "hydration_continuation", Path(__file__).with_name("continue_hydration.py")
)
MODULE = importlib.util.module_from_spec(SPEC)
SPEC.loader.exec_module(MODULE)


def make_parent(path: Path) -> None:
    for state in ("retained", "removed"):
        for seed in (1, 2):
            branch = path / f"{state}_seed{seed:02d}"
            branch.mkdir(parents=True)
            (branch / "native_state.json").write_text(
                json.dumps(dict(status="completed", accepted_production_ps=25))
            )
            for index in range(1, 6):
                folder = branch / f"production_{index:02d}"
                folder.mkdir()
                gate = dict(
                    candidate_hold=False,
                    process_accepted=True,
                    chemical_retention_accepted=True,
                    electronic=dict(scc=dict(passed=True)),
                    boundary=dict(box_unchanged=True, frozen_max_displacement_A=0),
                )
                (folder / "scientific_acceptance.json").write_text(json.dumps(gate))
                (folder / "restart.ncrst").write_text("accepted")
                (folder / "process.json").write_text("{}")


@pytest.mark.parametrize("status", ["running", "failed", "candidate_hold", "completed"])
def test_parent_status(tmp_path: Path, status: str) -> None:
    make_parent(tmp_path)
    file = tmp_path / "retained_seed01/native_state.json"
    file.write_text(json.dumps(dict(status=status, accepted_production_ps=25)))
    if status in {"failed", "candidate_hold"}:
        with pytest.raises(ValueError):
            MODULE.parent_ready(tmp_path)
    else:
        assert MODULE.parent_ready(tmp_path) == (status == "completed")


@pytest.mark.parametrize(
    "key", ["candidate_hold", "process_accepted", "chemical_retention_accepted"]
)
def test_parent_invalid_gate(tmp_path: Path, key: str) -> None:
    make_parent(tmp_path)
    path = tmp_path / "removed_seed02/production_05/scientific_acceptance.json"
    data = json.loads(path.read_text())
    data[key] = key == "candidate_hold"
    path.write_text(json.dumps(data))
    with pytest.raises(ValueError):
        MODULE.parent_ready(tmp_path)


@pytest.mark.parametrize("candidate", [False, True, "affinity"])
def test_five_blocks_and_candidate_stop(
    tmp_path: Path, monkeypatch: pytest.MonkeyPatch, candidate: bool
) -> None:
    parent = tmp_path / "parent"
    make_parent(parent)
    root = tmp_path / "new"
    branch = root / "retained_seed01"
    branch.mkdir(parents=True)
    (branch / "config.json").write_text(
        json.dumps(
            dict(continuation_parent=str(parent), state="retained", physical_core=12)
        )
    )
    state = root / "states/retained"
    state.mkdir(parents=True)
    (state / "audit.json").write_text("{}")

    def write_json(path: Path, data: dict) -> None:
        path.write_text(json.dumps(data))

    calls = []

    def execute(
        root: Path,
        branch: Path,
        name: str,
        start: Path,
        topology: Path,
        deadline: float,
    ) -> Path:
        calls.append((name, start))
        folder = branch / name
        folder.mkdir()
        (folder / "restart.ncrst").write_text("next")
        return folder

    monkeypatch.setitem(
        sys.modules, "parmed.amber", SimpleNamespace(AmberParm=lambda _: None)
    )
    monkeypatch.setitem(
        sys.modules,
        "nyl12_covalent.deacylation_hydration",
        SimpleNamespace(digest=lambda _: "digest", write_json=write_json),
    )
    monkeypatch.setitem(
        sys.modules,
        "nyl12_covalent.hydration_pair_gates",
        SimpleNamespace(validate_stage=lambda *args: dict(candidate_hold=candidate)),
    )
    monkeypatch.setitem(
        sys.modules,
        "nyl12_covalent.hydration_pair_native",
        SimpleNamespace(
            execute=execute, journal=lambda *args: None, verify_release=lambda _: None
        ),
    )
    monkeypatch.setattr(MODULE.os, "sched_getaffinity", lambda _: {12})
    import numpy as np

    monkeypatch.setattr(np, "load", lambda _: [])
    if candidate == "affinity":
        monkeypatch.setattr(MODULE.os, "sched_getaffinity", lambda _: {11})
        with pytest.raises(ValueError, match="affinity"):
            MODULE.run(branch)
        return
    MODULE.run(branch)
    status = json.loads((branch / "native_state.json").read_text())
    assert len(calls) == (1 if candidate else 5)
    assert status["accepted_production_ps"] == (5 if candidate else 25)
    assert status["status"] == ("candidate_hold" if candidate else "completed")
    assert calls[0][1] == branch / "inherited/restart.ncrst"
    assert (branch / "inherited/restart.ncrst").read_text() == "accepted"


def test_parent_wrong_duration(tmp_path: Path) -> None:
    make_parent(tmp_path)
    path = tmp_path / "retained_seed01/native_state.json"
    path.write_text(json.dumps(dict(status="completed", accepted_production_ps=20)))
    with pytest.raises(ValueError, match="duration"):
        MODULE.parent_ready(tmp_path)


def test_parent_scc_failure(tmp_path: Path) -> None:
    make_parent(tmp_path)
    path = tmp_path / "removed_seed01/production_01/scientific_acceptance.json"
    data = json.loads(path.read_text())
    data["electronic"]["scc"]["passed"] = False
    path.write_text(json.dumps(data))
    with pytest.raises(ValueError):
        MODULE.parent_ready(tmp_path)
