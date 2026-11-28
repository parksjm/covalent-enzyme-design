"""Independent confidence follow-through does not require successful Amber exits."""

import hashlib
import importlib.util
import json
from pathlib import Path
from types import SimpleNamespace

import pytest

from nyl12_covalent import ipsae2_prepare
from nyl12_covalent import matched_postprocess as target


def test_overlay_preserves_strict_legacy_and_canonical(tmp_path: Path) -> None:
    """Only explicit native_paths bypass the historical six-receipt count."""
    source = Path(ipsae2_prepare.__file__)
    original = source.read_bytes()
    destination = tmp_path / "ipsae2_prepare.py"
    hashes = target.write_ipsae2_overlay(source, destination)
    assert hashes["canonical_sha256"] == hashlib.sha256(original).hexdigest()
    spec = importlib.util.spec_from_file_location(
        "nyl12_covalent._overlay_test", destination
    )
    assert spec is not None and spec.loader is not None
    module = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(module)
    module.verify_runtime = lambda *args: None
    module.require_qualification = lambda *args: None
    receipt = tmp_path / "runtime.json"
    receipt.write_text("{}")
    kwargs = dict(
        campaign=tmp_path,
        output=tmp_path / "out",
        runtime_path=receipt,
        qualification_path=receipt,
        pairing_adapter=receipt,
        boltz_python=receipt,
        boltz_source_root=tmp_path,
        root=tmp_path,
    )
    with pytest.raises(ValueError, match="six native"):
        module.prepare_completed_campaign(**kwargs)
    with pytest.raises(ValueError, match="distinct"):
        module.prepare_completed_campaign(**kwargs, native_paths=[])
    native = tmp_path / "native.json"
    native.write_text('{"status":"failed"}')
    with pytest.raises(ValueError, match="not completed"):
        module.prepare_completed_campaign(**kwargs, native_paths=[native])
    assert source.read_bytes() == original
    with pytest.raises(ValueError, match="alias"):
        target.write_ipsae2_overlay(source, source)
    with pytest.raises(ValueError, match="changed"):
        target.write_ipsae2_overlay(source, destination)
    bad = tmp_path / "bad.py"
    bad.write_text("unsupported")
    with pytest.raises(ValueError, match="Unsupported"):
        target.write_ipsae2_overlay(bad, tmp_path / "bad_overlay.py")


@pytest.mark.parametrize("failure", ["none", "native", "mapping"])
def test_partial_failures_do_not_suppress_other_confidence(
    tmp_path: Path, monkeypatch: pytest.MonkeyPatch, failure: str
) -> None:
    """All native successes score after MM failures; failures retain explicit rows."""
    names = ["WT", "relay_prot101_05", "relay_prot101_07"]
    plan = {
        "seeds": [2026112801, 2026112802],
        "matched_comparison": {
            "candidate_names": names,
            "previous_seeds": [20261126, 20261127],
        },
        "candidates": [
            {"candidate": name, "gpu_uuid": f"gpu{i // 2}"}
            for i, name in enumerate(names)
        ],
    }
    plan_path = tmp_path / "plan.json"
    plan_path.write_text(json.dumps(plan))
    case_names = [f"{name}_seed_{seed}" for name in names for seed in plan["seeds"]]
    controller = {
        "cases": {case: {"status": "failed_mm_clash"} for case in case_names},
        "native_exit_status": {case: 0 for case in case_names},
    }
    if failure == "native":
        controller["native_exit_status"][case_names[0]] = 1
    (tmp_path / "controller").mkdir()
    (tmp_path / "controller/summary.json").write_text(json.dumps(controller))
    for case in case_names:
        work = tmp_path / "prediction/cases" / case
        work.mkdir(parents=True)
        (work / "native_prediction.json").write_text(
            '{"status":"native_prediction_completed"}'
        )
    called = []

    def prepare(**kwargs: object) -> Path:
        case = kwargs["native_paths"][0].parent.name
        called.append(case)
        if failure == "mapping" and case == case_names[0]:
            raise RuntimeError("Native mapping failed")
        output = kwargs["output"]
        output.mkdir(parents=True)
        config = output / "sidecar_config.json"
        config.write_text(json.dumps({"case": case}))
        return config

    fake_module = SimpleNamespace(prepare_completed_campaign=prepare)
    monkeypatch.setattr(
        target.importlib.util, "module_from_spec", lambda *a: fake_module
    )
    monkeypatch.setattr(
        target.importlib.util,
        "spec_from_file_location",
        lambda *a: SimpleNamespace(loader=SimpleNamespace(exec_module=lambda *a: None)),
    )
    monkeypatch.setattr(target, "_journal", lambda *a: None)
    monkeypatch.setattr(
        target,
        "poll_cases",
        lambda config: {"cases": {config["case"]: {"status": "completed"}}},
    )
    monkeypatch.setattr(
        target.subprocess, "run", lambda *a, **k: SimpleNamespace(returncode=0)
    )
    config = {
        "campaign_root": str(tmp_path),
        "output": str(tmp_path / "post"),
        "prediction_plan": str(plan_path),
        "preparation_module": "explicit.py",
        "preparation": {},
        "geometry_command": ["python", "geometry.py"],
        "input_sha256": {
            str(plan_path): hashlib.sha256(plan_path.read_bytes()).hexdigest()
        },
    }
    report = target.run_postprocess(config)
    assert set(report["cases"]) == set(case_names)
    assert len(called) == (5 if failure == "native" else 6)
    assert sum(case["status"] == "completed" for case in report["cases"].values()) == (
        6 if failure == "none" else 5
    )
    assert len(list((tmp_path / "post").glob("confidence_*.json"))) == 6
    config["input_sha256"][str(plan_path)] = "changed"
    with pytest.raises(ValueError, match="changed"):
        target.run_postprocess(config)


@pytest.mark.parametrize("code", [0, 1, 7])
def test_waiter_accepts_nonzero_controller_exits(
    tmp_path: Path, monkeypatch: pytest.MonkeyPatch, code: int
) -> None:
    """Initially absent status waits once, then any integer terminal code returns."""
    status = tmp_path / "status.json"
    monkeypatch.setattr(
        target.time,
        "sleep",
        lambda seconds: status.write_text(json.dumps({"exit_status": code})),
    )
    assert target.wait_for_controller(status, interval=1) == code
    status.write_text('{"exit_status":true}')
    with pytest.raises(ValueError, match="integer"):
        target.wait_for_controller(status, interval=1)
    with pytest.raises(ValueError, match="interval"):
        target.wait_for_controller(status, interval=0)
