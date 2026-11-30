"""Guard the six-model prepared Amber continuation without a native GPU launch."""

from __future__ import annotations

import importlib.util
import json
from pathlib import Path
from types import ModuleType, SimpleNamespace

import pytest

BASE = (
    Path(__file__).resolve().parents[1]
    / "design/nyl12_relay_ts_ensemble_20261126/three_state_generation_20261129/six_model_controls_20261129/amber_followthrough_20261129_attempt01/source"
)


def load(name: str) -> ModuleType:
    """Load new adapter source without importing the frozen package globally."""
    spec = importlib.util.spec_from_file_location(name, BASE / f"{name}.py")
    module = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(module)
    return module


@pytest.mark.parametrize("changed", [False, True])
def test_source_guard(
    tmp_path: Path, monkeypatch: pytest.MonkeyPatch, changed: bool
) -> None:
    """The execution release rejects any mutated frozen source or input."""
    module = load("amber_followthrough")
    item = tmp_path / "input"
    item.write_text("retained")
    release = dict(
        Amber_authorized=True,
        MD_authorized=False,
        max_models=6,
        target_phi_sign=1,
        input_sha256={str(item): module.digest(item)},
    )
    (tmp_path / "release.json").write_text(json.dumps(release))
    monkeypatch.setattr(module, "BASE", tmp_path)
    if changed:
        item.write_text("modified")
        with pytest.raises(ValueError, match="changed"):
            module.source_guard()
    else:
        assert module.source_guard() == release


@pytest.mark.parametrize("returncode,rms", [(0, 0.04), (0, 0.2), (1, 0.04)])
def test_minimize_prepared(
    tmp_path: Path, monkeypatch: pytest.MonkeyPatch, returncode: int, rms: float
) -> None:
    """Process exit and force convergence remain independent; exports use final coordinates."""
    module = load("prepared_minimization")
    topology = dict(atom_count=100, formal_solute_charge=-4)
    prepared = dict(
        status="prepared_without_minimization",
        dry_topology=topology,
        solvated_topology=topology,
        salt=dict(sodium_count=20, chloride_count=16),
    )
    (tmp_path / "preparation_acceptance.json").write_text(json.dumps(prepared))
    monkeypatch.setattr(module, "validate_four_ligand_topology", lambda *args: topology)
    paths = dict(engine=Path("/engine"))
    monkeypatch.setattr(module.qualified, "_paths", lambda config: paths)
    monkeypatch.setattr(module.qualified, "_environment", lambda *args: {})
    monkeypatch.setattr(module.qualified, "_process_record", lambda *args: None)

    def native(*args: object) -> SimpleNamespace:
        work = tmp_path / "minimization"
        (work / "min.out").write_text("finite final native output")
        assert args[1] == work
        return SimpleNamespace(returncode=returncode)

    monkeypatch.setattr(module.qualified, "_run", native)
    monkeypatch.setattr(module.qualified, "_final_results", lambda text: (-100.0, rms))
    saved = []
    endpoint = SimpleNamespace(
        strip=lambda mask: saved.append(mask),
        save=lambda path, **kwargs: saved.append(Path(path).name),
    )
    monkeypatch.setattr(module.parmed, "load_file", lambda *args, **kwargs: endpoint)
    monkeypatch.setattr(
        module, "export_canonical_heavy", lambda *args: dict(mapped=True)
    )
    if returncode:
        with pytest.raises(RuntimeError, match="exited 1"):
            module.minimize_prepared(tmp_path, dict(gpu="GPU-0"))
        assert not saved
    else:
        result = module.minimize_prepared(tmp_path, dict(gpu="GPU-0"))
        assert result["force_converged"] == (rms <= 0.05)
        assert "relaxed_amber_sequential.pdb" in saved
        assert (
            json.loads((tmp_path / "scientific_acceptance.json").read_text())["salt"]
            == prepared["salt"]
        )


def test_changed_topology_rejected(
    tmp_path: Path, monkeypatch: pytest.MonkeyPatch
) -> None:
    """A changed prepared charge or chemical audit cannot silently proceed."""
    module = load("prepared_minimization")
    (tmp_path / "preparation_acceptance.json").write_text(
        json.dumps(
            dict(
                status="prepared_without_minimization",
                dry_topology={},
                solvated_topology={},
            )
        )
    )
    monkeypatch.setattr(module.qualified, "_paths", lambda config: {})
    monkeypatch.setattr(
        module, "validate_four_ligand_topology", lambda *args: {"changed": True}
    )
    with pytest.raises(ValueError, match="audit changed"):
        module.minimize_prepared(tmp_path, {})
    assert not (tmp_path / "minimization").exists()
