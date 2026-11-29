"""Prove failed WT gates cannot launch designs or expand the fixed matrix."""

import importlib.util
import json
from pathlib import Path
from types import SimpleNamespace

import pytest

SPEC = importlib.util.spec_from_file_location(
    "conditional", Path(__file__).with_name("conditional_designs.py")
)
MOD = importlib.util.module_from_spec(SPEC)
SPEC.loader.exec_module(MOD)


def test_gate_and_wait(tmp_path: Path) -> None:
    gate = {
        "matched_design_followup_scientifically_eligible": True,
        "both_wt_physically_accepted": True,
        "one_wt_positive_ab_retained": True,
        "design_followup_launched": False,
    }
    assert MOD.allowed_gate(gate)
    for key in (
        "matched_design_followup_scientifically_eligible",
        "both_wt_physically_accepted",
        "one_wt_positive_ab_retained",
    ):
        assert not MOD.allowed_gate({**gate, key: False})
    path = tmp_path / "gate.json"
    with pytest.raises(TimeoutError):
        MOD.wait_gate(path, 0)
    path.write_text(json.dumps(gate))
    assert MOD.wait_gate(path, 1) == gate


@pytest.mark.parametrize("eligible", [True, False])
def test_only_fixed_two_designs_after_wt_gate(
    tmp_path: Path, monkeypatch: pytest.MonkeyPatch, eligible: bool
) -> None:
    cases = {}
    for candidate in MOD.CANDIDATES:
        work = tmp_path / candidate
        work.mkdir()
        (work / "native_prediction.json").write_text("{}")
        cases[candidate] = {str(seed): str(work) for seed in MOD.SEEDS}
    config = {
        "root": str(tmp_path),
        "candidates": list(MOD.CANDIDATES),
        "followthrough_adapter": "adapter.py",
        "native_runner": "native.py",
        "wt_gate": "gate.json",
        "output": str(tmp_path / "out"),
        "case_work": cases,
    }
    path = tmp_path / "config.json"
    path.write_text(json.dumps(config))
    launches = []
    follow = SimpleNamespace(
        validate_release=lambda config: None,
        journal=lambda *args: None,
        write=lambda p, value: p.write_text(json.dumps(value)),
        process_case=lambda config, seed, gpu: {
            "candidate": config["active_candidate"],
            "seed": seed,
        },
    )
    native = SimpleNamespace(run=lambda work, gpu: launches.append((work, gpu)))
    monkeypatch.setattr(
        MOD, "load", lambda name, path: follow if "followthrough" in name else native
    )
    monkeypatch.setattr(
        MOD,
        "wait_gate",
        lambda *args: {
            "matched_design_followup_scientifically_eligible": eligible,
            "both_wt_physically_accepted": eligible,
            "one_wt_positive_ab_retained": eligible,
            "design_followup_launched": False,
        },
    )
    MOD.run(path, 2026112801, "0")
    assert len(launches) == (2 if eligible else 0)
    result = json.loads((tmp_path / "out/decision_seed_2026112801.json").read_text())
    assert result["design_predictions_launched"] == len(launches)
    with pytest.raises(ValueError):
        MOD.run(path, 3, "0")


def test_staged_actual_seed_and_tensor_ids_match() -> None:
    root = Path(__file__).parent
    config = json.loads((root / "design_config.json").read_text())
    for candidate in MOD.CANDIDATES:
        for seed in MOD.SEEDS:
            work = Path(config["case_work"][candidate][str(seed)])
            plan = json.loads((work / "control_plan.json").read_text())
            command = plan["command"]
            assert command[command.index("--seed") + 1] == str(seed)
            assert plan["case"]["seed"] == seed
            assert Path(command[2]).stem == plan["case"]["case"]
            assert "--use_potentials" in command
            assert command[-2:] == ["--step_scale", "1.0"]
            assert "--no_kernels" in command
            assert plan["cache_sha256"]
            assert Path(plan["case"]["remote_output"]).is_relative_to(root)
