"""Adapt new independent-case receipts to the qualified ipSAE2 manifest schema."""

from __future__ import annotations

from pathlib import Path
from typing import Any

from nyl12_covalent.ipsae2_scoring import file_sha256


def case_identity(native: dict[str, Any]) -> str:
    """Return an unambiguous candidate/seed/workflow identity.

    Args:
        native: Completed independent-case native receipt.

    Returns:
        A safe single-directory identifier.
    """
    candidate, arm = native["candidate"], native["arm"]
    if any(
        Path(value).name != value or value in {".", ".."} for value in (candidate, arm)
    ):
        raise ValueError("Unsafe candidate or workflow identity")
    if arm not in {"lightning_with_server_msa", "upstream_with_local_msa"}:
        raise ValueError("Unknown workflow arm")
    return f"{candidate}_seed_{int(native['actual_seed'])}_{arm}"


def model_manifest(native: dict[str, Any], receipt_path: Path) -> dict[str, Any]:
    """Bind the exact native artifacts without canonicalizing coordinates.

    Args:
        native: Completed independent-case receipt with original output hashes.
        receipt_path: Immutable native receipt location.

    Returns:
        Model manifest accepted by the existing qualified scorer.
    """
    if native["status"] != "prediction_completed" or native["exit_status"] != 0:
        raise ValueError("Successful native prediction required")
    cif = Path(native["prediction_cif"])
    command = native["command"]
    if command[1] != "predict":
        raise ValueError("Expected native boltz predict input command")
    input_stem = Path(command[2]).stem
    stem = cif.stem
    paths = {
        "cif": cif,
        "pae": cif.parent / f"pae_{stem}.npz",
        "confidence": cif.parent / f"confidence_{stem}.json",
        "plddt": cif.parent / f"plddt_{stem}.npz",
        "structure": cif.parents[2] / "processed/structures" / f"{input_stem}.npz",
    }
    artifacts = {}
    for key, path in paths.items():
        digest = file_sha256(path)
        if key != "structure" and native["output_sha256"].get(str(path)) != digest:
            raise ValueError(f"Native output hash mismatch: {key}")
        artifacts[key] = {"path": str(path), "sha256": digest}
    return {
        "case_id": case_identity(native),
        "candidate": native["candidate"],
        "seed": native["actual_seed"],
        "arm": native["arm"],
        "native_receipt": {
            "path": str(receipt_path),
            "sha256": file_sha256(receipt_path),
        },
        "artifacts": artifacts,
    }


def pairing_groups(pairing: dict[str, Any]) -> list[list[str]]:
    """Validate and preserve native beta identities for four mature protomers.

    Args:
        pairing: Existing assessment protein-pairing evidence.

    Returns:
        Alpha/native-beta groups; no canonical-chain substitution.
    """
    pairs = pairing["physical_pairs"]
    if (
        pairing["physical_pairs_verified"] is not True
        or set(pairs) != set("ABCD")
        or set(pairs.values()) != set("EFGH")
    ):
        raise ValueError("Verified native alpha/beta bijection required")
    return [[alpha, pairs[alpha]] for alpha in "ABCD"]
