"""Require same-coordinate energy and force equivalence before cross-build pooling."""

from __future__ import annotations

import json
from pathlib import Path
from typing import Any
import math

from nyl12_covalent.neb_umbrella_campaign import digest


def combination_gate(config: dict[str, Any]) -> dict[str, Any]:
    """Validate the prospectively specified two-build Hamiltonian comparison.

    Args:
        config: Frozen expected Hamiltonian, engines, tolerances and descriptor path.

    Returns:
        Accepted immutable proof, or an explicit pending/rejected exclusion record.

    Raises:
        ValueError: An ostensibly accepted comparison violates its fixed contract.
    """
    path = Path(config["combination_acceptance"])
    if not path.exists():
        return dict(
            accepted=False,
            status="pending",
            reason="Same-coordinate DFTB3/MM energy and force comparison absent",
            descriptor=str(path),
        )
    proof = json.loads(path.read_text())
    if proof["schema_version"] != 1 or proof["status"] not in {
        "accepted",
        "pending",
        "rejected",
    }:
        raise ValueError("Invalid shared-Hamiltonian descriptor schema/status")
    if proof["status"] != "accepted":
        if proof["accepted"] is not False:
            raise ValueError("Inconsistent pending/rejected Hamiltonian descriptor")
        return dict(
            accepted=False,
            status=proof["status"],
            descriptor=str(path),
            descriptor_sha256=digest(path),
            reason="Verbena samples retained pending accepted energy/forces equivalence",
        )
    if proof["accepted"] is not True:
        raise ValueError("Accepted shared-Hamiltonian descriptor lacks acceptance")
    if proof["physical_hamiltonian_sha256"] != config["physical_hamiltonian_sha256"]:
        raise ValueError("Shared physical Hamiltonian identity differs")
    if proof["engine_sha256"] != config["combination_engine_sha256"]:
        raise ValueError("Cross-build engine identity differs")
    if proof["tolerances"] != config["combination_tolerances"]:
        raise ValueError("Prospective cross-build tolerances changed")
    for name, tolerance in config["combination_tolerances"].items():
        value = proof["comparison"][name]
        if (
            not isinstance(value, (int, float))
            or not math.isfinite(value)
            or value < 0
            or value > tolerance
        ):
            raise ValueError("Cross-build numerical equivalence failed:" + name)
    if set(proof["input_sha256"]) != {"topology", "coordinates_Nalpha", "coordinates_leave", "scientific_settings"}:
        raise ValueError(
            "Require matched topology, coordinates and scientific settings"
        )
    if len(proof["parameter_sha256"]) != 16 or not proof["evidence_sha256"]:
        raise ValueError(
            "Require complete16-file3ob parameters and comparison evidence"
        )
    for value in [*proof["input_sha256"].values(), *proof["parameter_sha256"].values()]:
        if len(value) != 64 or any(c not in "0123456789abcdef" for c in value):
            raise ValueError("Invalid shared-Hamiltonian input identity")
    for name, expected in proof["evidence_sha256"].items():
        if digest(path.parent / name) != expected:
            raise ValueError("Cross-build comparison evidence changed:" + name)
    return dict(
        accepted=True,
        status="accepted",
        descriptor=str(path),
        descriptor_sha256=digest(path),
        proof=proof,
    )
