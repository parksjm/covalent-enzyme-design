"""Regression for the actual accepted two-coordinate Hamiltonian proof."""

from __future__ import annotations

import importlib.util
import json
from pathlib import Path

import pytest

ROOT = Path(__file__).resolve().parent
SPEC = importlib.util.spec_from_file_location("actual_gate", ROOT / "combination_gate.py")
assert SPEC is not None and SPEC.loader is not None
GATE = importlib.util.module_from_spec(SPEC)
SPEC.loader.exec_module(GATE)


def test_actual_two_state_evidence() -> None:
    """Verify every actual retained evidence digest through the production adapter."""
    config = json.loads((ROOT / "config.json").read_text())
    assert GATE.combination_gate(config)["accepted"] is True


@pytest.mark.parametrize("key", ["coordinates_Nalpha", "coordinates_leave"])
def test_both_coordinate_identities_required(tmp_path: Path, key: str) -> None:
    """Reject an accepted claim missing either compared proton-state coordinate."""
    config = json.loads((ROOT / "config.json").read_text())
    proof = json.loads(Path(config["combination_acceptance"]).read_text())
    del proof["input_sha256"][key]
    candidate = tmp_path / "proof.json"
    candidate.write_text(json.dumps(proof))
    config["combination_acceptance"] = str(candidate)
    with pytest.raises(ValueError, match="Require matched"):
        GATE.combination_gate(config)
