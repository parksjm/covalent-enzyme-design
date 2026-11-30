"""Qualify reusable per-case preparation/run callbacks without native calculations."""

from __future__ import annotations

import hashlib
import json
from pathlib import Path
from types import SimpleNamespace

import pytest

from nyl12_covalent import design_postprediction_amber as stage


def write(path: Path, data: object) -> None:
    """Write a minimal JSON fixture."""
    path.write_text(json.dumps(data))


@pytest.fixture
def config(tmp_path: Path) -> dict:
    """Supply isolated explicit per-case paths and matched method configuration."""
    protocol = dict(
        target_phi_sign=1,
        input_sha256={},
        legacy_processor="/legacy",
        relaxation_config=dict(mapping="/map", mol2="/mol2"),
    )
    return dict(
        Amber_authorized=True,
        MD_authorized=False,
        protocol=protocol,
        case=dict(
            case="actual_seed1",
            candidate="actual",
            seed=1,
            native_receipt=str(tmp_path / "native.json"),
            case_input=str(tmp_path / "input.json"),
        ),
        work=str(tmp_path / "work"),
        native_qc=str(tmp_path / "qc.json"),
        qualified_source_root=str(tmp_path / "qualified"),
        qualified_minimizer=str(tmp_path / "minimizer.py"),
        chemical_gate=str(tmp_path / "gate.py"),
        source_sha256={},
    )


@pytest.mark.parametrize("problem", ["none", "source", "qc_seed", "native_seed"])
def test_qualified_source_and_native_gate(
    config: dict, monkeypatch: pytest.MonkeyPatch, problem: str
) -> None:
    """An exact package origin and the entire source/input closure are required."""
    import nyl12_covalent

    folder = Path(config["qualified_source_root"])
    folder.mkdir()
    init = folder / "__init__.py"
    init.write_text("qualified")
    monkeypatch.setattr(nyl12_covalent, "__file__", str(init))
    paths = [
        init,
        *(
            Path(config[key])
            for key in ("qualified_minimizer", "chemical_gate", "native_qc")
        ),
        Path(config["case"]["native_receipt"]),
        Path(config["case"]["case_input"]),
    ]
    for path in paths[1:]:
        write(
            path,
            dict(
                physically_accepted=True,
                candidate=config["case"]["candidate"],
                actual_seed=config["case"]["seed"],
                seed=config["case"]["seed"],
                case=config["case"]["case"],
            ),
        )
    for key in ("approved_reference_manifest", "canonical_adapter", "legacy_processor"):
        config["protocol"][key] = str(init)
    for key in ("mol2", "mapping", "engine", "tleap"):
        config["protocol"]["relaxation_config"][key] = str(init)
    config["protocol"]["relaxation_config"]["release"] = str(folder)
    config["source_sha256"] = {
        str(path): hashlib.sha256(path.read_bytes()).hexdigest() for path in paths
    }
    if problem == "source":
        init.write_text("edited")
        with pytest.raises(ValueError, match="changed"):
            stage.validate_config(config)
    elif problem in {"qc_seed", "native_seed"}:
        path = Path(
            config["native_qc"]
            if problem == "qc_seed"
            else config["case"]["native_receipt"]
        )
        wrong = json.loads(path.read_text())
        wrong["actual_seed" if problem == "qc_seed" else "seed"] += 1
        write(path, wrong)
        config["source_sha256"][str(path)] = hashlib.sha256(
            path.read_bytes()
        ).hexdigest()
        with pytest.raises(ValueError, match="identity"):
            stage.validate_config(config)
    else:
        stage.validate_config(config)
        config["MD_authorized"] = True
        with pytest.raises(ValueError, match="Amber-only"):
            stage.validate_config(config)


@pytest.mark.parametrize("clash", [False, True])
def test_prepare_case(
    config: dict, monkeypatch: pytest.MonkeyPatch, clash: bool
) -> None:
    """Canonical severe clashes block LEAP; accepted preparation produces the ready contract."""
    from nyl12_covalent import design_model_relaxation, matched_original_amber

    monkeypatch.setattr(stage, "validate_config", lambda config: None)
    monkeypatch.setattr(
        matched_original_amber, "_canonicalize", lambda *args: Path("/canonical.pdb")
    )
    monkeypatch.setattr(
        matched_original_amber, "severe_clashes", lambda path: dict(accepted=not clash)
    )
    calls = []

    def prepare(*args: object, **kwargs: object) -> dict:
        calls.append(kwargs)
        return dict(status="prepared_without_minimization")

    monkeypatch.setattr(design_model_relaxation, "relax_model", prepare)
    if clash:
        with pytest.raises(ValueError, match="severe"):
            stage.prepare_case(config)
        assert not calls
    else:
        result = stage.prepare_case(config)
        assert result["native_accepted"] is True
        assert calls == [dict(preparation_only=True)]
        assert (
            json.loads((Path(config["work"]) / "case_ready.json").read_text()) == result
        )


@pytest.mark.parametrize(
    "occupied,clash", [(False, False), (False, True), (True, False)]
)
def test_run_case(
    config: dict, monkeypatch: pytest.MonkeyPatch, occupied: bool, clash: bool
) -> None:
    """GPU exclusion is enforced; force failure is retained separately from chemistry."""
    from nyl12_covalent import design_case_postprocessing, matched_original_amber

    monkeypatch.setattr(stage, "validate_config", lambda config: None)
    monkeypatch.setattr(
        matched_original_amber, "severe_clashes", lambda path: dict(accepted=not clash)
    )
    work = Path(config["work"])
    work.mkdir()
    write(
        work / "case_ready.json",
        dict(case=config["case"]["case"], native_accepted=True),
    )
    engine = work / "engine"
    engine.write_text("qualified engine")
    config["protocol"]["relaxation_config"]["engine"] = str(engine)
    monkeypatch.setattr(matched_original_amber, "ENGINE", engine)
    monkeypatch.setattr(
        matched_original_amber,
        "ENGINE_SHA256",
        hashlib.sha256(engine.read_bytes()).hexdigest(),
    )
    monkeypatch.setattr(
        stage.subprocess,
        "run",
        lambda *args, **kwargs: SimpleNamespace(
            stdout="GPU-test, 123\n" if occupied else ""
        ),
    )
    Path(config["qualified_minimizer"]).write_text(
        'def minimize_prepared(path, config):\n    return {"force_converged": False, "final_rms_gradient": 0.2}\n'
    )
    Path(config["chemical_gate"]).write_text(
        'def audit(path, output):\n    return {"accepted": True}\n'
    )
    monkeypatch.setattr(
        design_case_postprocessing,
        "process_design_case",
        lambda **kwargs: dict(case=kwargs["case"], checked=True),
    )
    if occupied:
        with pytest.raises(RuntimeError, match="compute client"):
            stage.run_case(config, "GPU-test")
    else:
        result = stage.run_case(config, "GPU-test")
        assert result["force_converged"] is False
        assert result["chemical_after_accepted"] is True
        assert result["endpoint_assembly_accepted"] is (not clash)
        assert (work / "endpoint_assembly_QC.json").exists()
        assert result["MD_launched"] is False
        assert (work / "scientific_acceptance.json").exists()


def test_main_prepare(
    config: dict, tmp_path: Path, monkeypatch: pytest.MonkeyPatch
) -> None:
    """The public CLI dispatches only the explicitly selected config and stage."""
    path = tmp_path / "config.json"
    write(path, config)
    monkeypatch.setattr("sys.argv", ["adapter", "prepare", "--config", str(path)])
    calls = []
    monkeypatch.setattr(stage, "prepare_case", lambda config: calls.append(config))
    stage.main()
    assert calls == [config]


def test_explicit_host_engine_and_remote_probe_contract(
    config: dict, monkeypatch: pytest.MonkeyPatch
) -> None:
    """Qualified native CUDA probes and namespaced transport options coexist."""
    from nyl12_covalent import design_gpu_guard
    import socket

    config["engine_qualification"] = dict(
        accepted=True,
        hostname=socket.gethostname(),
        engine=str(Path(config["work"]) / "engine"),
        engine_sha256=hashlib.sha256(b"qualified engine").hexdigest(),
    )
    config["gpu_runtime"] = {"explicit_remote_probe": True}
    config["minimizer_options"] = {"remote_spec": {"host": "azalea"}}
    monkeypatch.setattr(
        design_gpu_guard, "require_idle", lambda *args: {"accepted": True}
    )
    test_run_case(config, monkeypatch, occupied=False, clash=False)
    assert (Path(config["work"]) / "gpu_resource_gate.json").exists()
