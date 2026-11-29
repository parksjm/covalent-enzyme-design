"""Native gate checks independent of scientific file generation."""

import json
from pathlib import Path
from typing import Any

import numpy as np
import pytest

import native_gate as gate
from nyl12_covalent.af3_postprocess import AtomSite


def site(chain: str, x: float) -> AtomSite:
    """Make an exact coordinate record for strict-distance tests."""
    return AtomSite(1, "C", "CA", "ALA", chain, 1, (x, 0.0, 0.0), 90.0)


def test_strict_clashes() -> None:
    """Exclude same-chain pairs and the exact one-Angstrom boundary."""
    assert gate.raw_clashes([site("A", 0), site("B", 1)])["accepted"]
    assert gate.raw_clashes([site("A", 0), site("A", 0.1)])["accepted"]
    assert (
        gate.raw_clashes([site("A", 0), site("I", 0.1)])[
            "interchain_heavy_pairs_below_threshold"
        ]
        == 1
    )
    for sites in [[], [site("A", np.nan)]]:
        with pytest.raises(ValueError):
            gate.raw_clashes(sites)


@pytest.fixture
def prepared(tmp_path: Path, monkeypatch: pytest.MonkeyPatch) -> tuple:
    """Set explicit new-source boundaries and stub already-tested scientific APIs."""
    monkeypatch.setattr(gate, "CONTROL_ROOT", tmp_path)
    raw = tmp_path / "runs" / "model.cif"
    raw.parent.mkdir()
    raw.write_text("native source retained")
    case = tmp_path / "case.json"
    case.write_text(
        json.dumps(
            {"remote_output": str(raw.parent), "sequences": {"alpha": "A", "beta": "A"}}
        )
    )
    ligand = tmp_path / "ligand.json"
    ligand.write_text(
        json.dumps({"ligand_atom_maps": {"boltz": {c: {"C1": "C1"} for c in "IJKL"}}})
    )
    monkeypatch.setattr(
        gate, "audit_prediction", lambda *args: {"software_graph_acceptance": True}
    )
    monkeypatch.setattr(
        gate, "read_atom_sites", lambda *args: [site("A", 0), site("B", 3)]
    )
    monkeypatch.setattr(gate, "native_protein_graph", lambda *args: {"connected": True})
    return raw, case, ligand, tmp_path / "gate"


def test_acceptance_immutable(prepared: tuple) -> None:
    """Keep source hashes and refuse replacement of an existing receipt."""
    result = gate.inspect_case(*prepared)
    assert result["accepted"] and len(result["input_sha256"]) == 3
    with pytest.raises(FileExistsError):
        gate.inspect_case(*prepared)


@pytest.mark.parametrize(
    "failure", ["outside", "old_output", "map", "clash", "disconnected", "identity"]
)
def test_failed_receipts(
    prepared: tuple, monkeypatch: pytest.MonkeyPatch, failure: str
) -> None:
    """Each scientific/provenance failure raises and persists rejected evidence."""
    raw, case, ligand, output = prepared
    if failure == "outside":
        monkeypatch.setattr(gate, "CONTROL_ROOT", output)
    elif failure == "old_output":
        data = json.loads(case.read_text())
        data["remote_output"] = str(output)
        case.write_text(json.dumps(data))
    elif failure == "map":
        ligand.write_text(json.dumps({"ligand_atom_maps": {"boltz": {}}}))
    elif failure == "clash":
        monkeypatch.setattr(
            gate, "read_atom_sites", lambda *args: [site("A", 0), site("I", 0.2)]
        )
    elif failure == "disconnected":
        monkeypatch.setattr(
            gate, "native_protein_graph", lambda *args: {"connected": False}
        )
    else:

        def reject(*args: Any) -> dict:
            """Represent existing identity gate rejection."""
            raise ValueError("Invalid native sequence")

        monkeypatch.setattr(gate, "audit_prediction", reject)
    with pytest.raises(ValueError):
        gate.inspect_case(raw, case, ligand, output)
    receipt = json.loads((output / "native_gate.json").read_text())
    assert not receipt["accepted"] and receipt["error_type"] == "ValueError"


def test_cli_paths(monkeypatch: pytest.MonkeyPatch, tmp_path: Path) -> None:
    """Pass explicit CLI paths to the same validated native gate implementation."""
    paths = [
        tmp_path / name for name in ["native.cif", "case.json", "ligand.json", "output"]
    ]
    called = []
    monkeypatch.setattr(gate.sys, "argv", ["native_gate.py", *map(str, paths)])
    monkeypatch.setattr(gate, "inspect_case", lambda *args: called.append(args))
    gate.main()
    assert called == [tuple(paths)]
