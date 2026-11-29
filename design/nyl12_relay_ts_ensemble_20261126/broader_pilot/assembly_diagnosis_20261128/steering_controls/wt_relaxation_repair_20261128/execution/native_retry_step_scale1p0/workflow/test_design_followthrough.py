"""Qualify release validation, physical progression and per-case orchestration."""

import importlib.util
import json
from pathlib import Path
import sys
from types import ModuleType

import pytest

SPEC = importlib.util.spec_from_file_location(
    "followthrough", Path(__file__).with_name("design_followthrough.py")
)
MOD = importlib.util.module_from_spec(SPEC)
SPEC.loader.exec_module(MOD)


def test_gate_requires_physics_then_pose() -> None:
    rows = [
        {
            "seed": seed,
            "native_accepted": True,
            "force_converged": True,
            "positive_ab_after": 1,
            "chemical_after_accepted": True,
        }
        for seed in (2026112801, 2026112802)
    ]
    assert MOD.decision(rows)["matched_design_followup_scientifically_eligible"]
    rows[0]["force_converged"] = False
    assert not MOD.decision(rows)["matched_design_followup_scientifically_eligible"]
    rows[0]["force_converged"] = True
    for row in rows:
        row["positive_ab_after"] = 0
    assert not MOD.decision(rows)["matched_design_followup_scientifically_eligible"]
    with pytest.raises(ValueError):
        MOD.decision(rows[:1])


def setup(tmp_path: Path) -> dict:
    """Construct pinned fake inputs without executing a scientific engine."""
    pinned = tmp_path / "pin"
    pinned.write_text("immutable")
    return {
        "target_phi_sign": 1,
        "candidates": ["relay_prot101_03", "relay_prot101_07"],
        "seeds": [2026112801, 2026112802],
        "input_sha256": {str(pinned): MOD.digest(pinned)},
    }


@pytest.mark.parametrize("change", ["sign", "candidate", "seed", "pin", "empty"])
def test_source_and_scope_fail_closed(tmp_path: Path, change: str) -> None:
    config = setup(tmp_path)
    MOD.validate_release(config)
    if change == "sign":
        config["target_phi_sign"] = -1
    if change == "candidate":
        config["candidates"] = ["WT", "design"]
    if change == "seed":
        config["seeds"] = [1, 2]
    if change == "pin":
        (tmp_path / "pin").write_text("changed")
    if change == "empty":
        config["input_sha256"] = {}
    with pytest.raises(ValueError):
        MOD.validate_release(config)


@pytest.mark.parametrize("accepted", [True, False])
@pytest.mark.parametrize("chemical_accepted", [True, False])
def test_real_path_wiring_and_failure_gate(
    tmp_path: Path,
    monkeypatch: pytest.MonkeyPatch,
    accepted: bool,
    chemical_accepted: bool,
) -> None:
    config = setup(tmp_path)
    work = tmp_path / "WT_seed_2026112801"
    work.mkdir()
    cif = work / "new.cif"
    cif.write_text("new coordinates")
    MOD.write(work / "control_plan.json", {"case": {"remote_output": "OLD"}})
    MOD.write(
        work / "native_prediction.json",
        {
            "case": "source_internal_case",
            "status": "native_prediction_completed",
            "exit_status": 0,
            "prediction_cif": str(cif),
            "prediction_cif_sha256": MOD.digest(cif),
            "command": [
                "boltz",
                "predict",
                "NEW.yaml",
                "--out_dir",
                str(work / "runs"),
            ],
            "ligand_graph_manifest": str(tmp_path / "graph.json"),
        },
    )
    amber = tmp_path / "amber.json"
    MOD.write(amber, {"relaxation_config": {"gpu": "old"}})
    overlay = tmp_path / "prepare.py"
    overlay.write_text(
        'def prepare_completed_campaign(**kwargs):\n    from pathlib import Path\n    import json\n    p=kwargs["output"].with_suffix(".json")\n    p.write_text(json.dumps({"native_paths":[str(x) for x in kwargs["native_paths"]]}))\n    return p\n'
    )
    config.update(
        native_root=str(tmp_path),
        active_candidate="relay_prot101_03",
        case_work={"relay_prot101_03": {"2026112801": str(work)}},
        output=str(tmp_path / "results"),
        root=str(tmp_path),
        ipsae_overlay=str(overlay),
        boltz_python="qualified_boltz_python",
        native_gate_script="native_gate.py",
        chemistry_python="qualified_chemistry_python",
        chemistry_gate_script="chemistry_gate.py",
        ipsae_preparation={},
        amber_template=str(amber),
    )
    gate = ModuleType("native_gate")
    calls = []

    def inspect(raw: Path, case: Path, graph: Path, out: Path) -> dict:
        case_data = json.loads(case.read_text())
        assert case_data["remote_output"] == str(work / "runs")
        assert case_data["input"] == "NEW.yaml"
        result = {"accepted": accepted}
        out.mkdir()
        MOD.write(out / "native_gate.json", result)
        if not accepted:
            raise ValueError("clash")
        return result

    gate.inspect_case = inspect
    sidecar = ModuleType("nyl12_covalent.ipsae2_sidecar")
    sidecar.poll_cases = lambda config: {"cases": config}
    engine = ModuleType("nyl12_covalent.matched_original_amber")

    def amber_case(case: dict, plan: dict, output: Path) -> dict:
        calls.append(case)
        assert case["native_receipt"] == str(work / "native_prediction.json")
        assert plan["relaxation_config"]["gpu"] == "1"
        return {
            "status": "completed",
            "postprocess": str(tmp_path / "postprocess"),
            "force_converged": True,
            "positive_ab_after": 1,
        }

    engine.run_case = amber_case

    def fake_subprocess(argv: list, **kwargs: object) -> object:
        if argv[0] == "qualified_chemistry_python":
            from types import SimpleNamespace

            MOD.write(
                Path(argv[argv.index("--output") + 1]), {"accepted": chemical_accepted}
            )
            return SimpleNamespace(returncode=0 if chemical_accepted else 2)
        from types import SimpleNamespace

        try:
            inspect(*[Path(x) for x in argv[2:]])
            return SimpleNamespace(returncode=0)
        except ValueError:
            return SimpleNamespace(returncode=1)

    monkeypatch.setattr(MOD.subprocess, "run", fake_subprocess)
    monkeypatch.setitem(sys.modules, "native_gate", gate)
    monkeypatch.setitem(sys.modules, "nyl12_covalent.ipsae2_sidecar", sidecar)
    monkeypatch.setitem(sys.modules, "nyl12_covalent.matched_original_amber", engine)
    result = MOD.process_case(config, 2026112801, "1")
    assert result["native_accepted"] is (accepted and chemical_accepted)
    assert len(calls) == int(accepted and chemical_accepted)


@pytest.mark.parametrize("failure", [True, False])
def test_main_preserves_terminal_outcomes(
    tmp_path: Path, monkeypatch: pytest.MonkeyPatch, failure: bool
) -> None:
    config = {"root": str(tmp_path), "output": str(tmp_path / "out")}
    path = tmp_path / "config.json"
    MOD.write(path, config)
    (tmp_path / "out").mkdir()
    events = []
    monkeypatch.setattr(
        sys, "argv", ["followthrough", str(path), "--seed", "2026112801", "--gpu", "0"]
    )
    monkeypatch.setattr(MOD, "journal", lambda *args: events.append(args))

    def process(*args: object) -> dict:
        if failure:
            raise RuntimeError("explicit engine failure")
        return {"completed": True}

    monkeypatch.setattr(MOD, "process_case", process)
    if failure:
        with pytest.raises(RuntimeError):
            MOD.main()
        assert (tmp_path / "out/worker_2026112801_failed.json").exists()
    else:
        MOD.main()
        assert (tmp_path / "out/worker_2026112801.json").exists()
    assert events[0][1] == "intent"
    assert events[-1][1] == "outcome"


def test_post_MM_chemistry_cannot_be_overridden_by_force() -> None:
    rows = [
        {
            "seed": seed,
            "native_accepted": True,
            "force_converged": True,
            "chemical_after_accepted": True,
            "positive_ab_after": 4,
        }
        for seed in (2026112801, 2026112802)
    ]
    assert MOD.decision(rows)["matched_design_followup_scientifically_eligible"]
    rows[1]["chemical_after_accepted"] = False
    assert not MOD.decision(rows)["matched_design_followup_scientifically_eligible"]
