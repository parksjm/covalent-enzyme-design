"""No cross-build pooling before exact matched energy and forces acceptance."""

from __future__ import annotations

from copy import deepcopy
import json
from pathlib import Path
import pytest

from combination_gate import combination_gate
from nyl12_covalent.neb_umbrella_campaign import digest


def config(tmp_path: Path) -> tuple[dict, dict]:
    """Create a fully source-bound prospective energy/forces comparison fixture."""
    evidence = tmp_path / "report.json"
    evidence.write_text("{}")
    tolerances = dict(
        energy_abs_difference_kcal_mol=1e-4,
        force_max_abs_difference_kcal_mol_A=1e-3,
        force_rms_difference_kcal_mol_A=1e-4,
    )
    engines = dict(azalea="a" * 64, verbena="b" * 64)
    cfg = dict(
        combination_acceptance=str(tmp_path / "combination_acceptance.json"),
        physical_hamiltonian_sha256="c" * 64,
        combination_engine_sha256=engines,
        combination_tolerances=tolerances,
    )
    proof = dict(
        schema_version=1,
        status="accepted",
        accepted=True,
        physical_hamiltonian_sha256="c" * 64,
        engine_sha256=engines,
        tolerances=tolerances,
        comparison={key: val / 10 for key, val in tolerances.items()},
        input_sha256={
            key: "d" * 64 for key in ["topology", "coordinates_Nalpha", "coordinates_leave", "scientific_settings"]
        },
        parameter_sha256={f"parameter{i}": "e" * 64 for i in range(16)},
        evidence_sha256={"report.json": digest(evidence)},
    )
    return cfg, proof


def test_pending_rejected_samples_wait_explicitly(tmp_path: Path) -> None:
    """Absent, pending and rejected descriptors cannot release Verbena samples."""
    cfg, proof = config(tmp_path)
    assert combination_gate(cfg)["status"] == "pending"
    for status in ["pending", "rejected"]:
        proof.update(status=status, accepted=False)
        Path(cfg["combination_acceptance"]).write_text(json.dumps(proof))
        actual = combination_gate(cfg)
        assert not actual["accepted"]
        assert actual["status"] == status


def test_accepted_source_bound_energy_and_forces(tmp_path: Path) -> None:
    """Only fixed complete inputs, unchanged evidence and in-tolerance values pass."""
    cfg, proof = config(tmp_path)
    path = Path(cfg["combination_acceptance"])
    path.write_text(json.dumps(proof))
    actual = combination_gate(cfg)
    assert actual["accepted"] and actual["descriptor_sha256"] == digest(path)
    (tmp_path / "report.json").write_text("changed")
    with pytest.raises(ValueError, match="evidence changed"):
        combination_gate(cfg)


@pytest.mark.parametrize(
    "mode",
    [
        "schema",
        "contradict",
        "acceptedfalse",
        "hamiltonian",
        "engine",
        "tolerance",
        "energy",
        "force_max",
        "force_rms",
        "nan",
        "negative",
        "inputs",
        "parameter_count",
        "hash",
        "evidence",
    ],
)
def test_invalid_accepted_crossbuild_rejected(tmp_path: Path, mode: str) -> None:
    """Acceptance flags cannot override numerical/input/engine/provenance failures."""
    cfg, original = config(tmp_path)
    proof = deepcopy(original)
    if mode == "schema":
        proof["schema_version"] = 2
    if mode == "contradict":
        proof["status"] = "pending"
    if mode == "acceptedfalse":
        proof["accepted"] = False
    if mode == "hamiltonian":
        proof["physical_hamiltonian_sha256"] = "f" * 64
    if mode == "engine":
        proof["engine_sha256"]["verbena"] = "f" * 64
    if mode == "tolerance":
        proof["tolerances"]["energy_abs_difference_kcal_mol"] = 1.0
    if mode == "energy":
        proof["comparison"]["energy_abs_difference_kcal_mol"] = 1.0
    if mode == "force_max":
        proof["comparison"]["force_max_abs_difference_kcal_mol_A"] = 1.0
    if mode == "force_rms":
        proof["comparison"]["force_rms_difference_kcal_mol_A"] = 1.0
    if mode == "nan":
        proof["comparison"]["force_rms_difference_kcal_mol_A"] = float("nan")
    if mode == "negative":
        proof["comparison"]["energy_abs_difference_kcal_mol"] = -1.0
    if mode == "inputs":
        del proof["input_sha256"]["coordinates_Nalpha"]
    if mode == "parameter_count":
        del proof["parameter_sha256"]["parameter0"]
    if mode == "hash":
        proof["input_sha256"]["topology"] = "bad"
    if mode == "evidence":
        proof["evidence_sha256"] = {}
    Path(cfg["combination_acceptance"]).write_text(json.dumps(proof))
    with pytest.raises(ValueError):
        combination_gate(cfg)
