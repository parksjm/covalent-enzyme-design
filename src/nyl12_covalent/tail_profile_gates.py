"""Explicit exploratory tail release gates, independent of legacy validation."""

from __future__ import annotations

from collections.abc import Callable
import hashlib
import json
from pathlib import Path
from typing import Any

from .design_sequence_recovery import mapped_positions, precursor_from_copies
from .prospective_tail_masks import build_profiles

ProfileValidator = Callable[[dict[str, Any], dict[str, Any]], None]

PARENTS = (
    "maximum_bin_primary_01",
    "earlier_shoulder_primary_04",
    "later_shoulder_provisional",
)


def digest(path: Path) -> str:
    """Return the SHA256 of an existing input or source artifact."""
    return hashlib.sha256(path.read_bytes()).hexdigest()


def verify_hashes(hashes: dict[str, str]) -> None:
    """Fail when any manifest-listed immutable source or input has changed."""
    if not hashes:
        raise ValueError("Nonempty frozen source closure required")
    for name, expected in hashes.items():
        if not Path(name).is_absolute() or digest(Path(name)) != expected:
            raise ValueError(f"Frozen source/input hash mismatch: {name}")


def validate_baseline(baseline: dict[str, Any]) -> None:
    """Require the approved three native parents and positive-pose protocol."""
    if baseline["target_phi_sign"] != 1 or baseline["RFD3"] is not False:
        raise ValueError("Require explicit positive phi and no RFD3")
    if tuple(p["id"] for p in baseline["templates"]) != PARENTS:
        raise ValueError("Canonical source-parent mapping changed")
    audit = baseline["parser_audit"]
    if audit["accepted"] is not True or [p["name"] for p in audit["templates"]] != list(
        PARENTS
    ):
        raise ValueError("Native parent parser receipts missing or reordered")
    for template, receipt in zip(
        baseline["templates"], audit["templates"], strict=True
    ):
        if digest(Path(template["pdb"])) != receipt["pdb_sha256"]:
            raise ValueError("Native parent PDB does not match its parser receipt")
    if Path(baseline["checkpoint"]).name != "ligandmpnn_v_32_010_25.pt":
        raise ValueError("Unapproved LigandMPNN checkpoint")
    build_profiles(baseline)


def validate_profile(profile: dict[str, Any], baseline: dict[str, Any]) -> None:
    """Require an exact named release of the audited baseline, including all ties."""
    expected = build_profiles(baseline)[profile["profile_id"]]
    for key in (
        "mask",
        "released_precursor_positions",
        "protected_precursor_positions",
        "tied_positions",
        "redesigned_residues",
        "counts",
    ):
        if profile[key] != expected[key]:
            raise ValueError(f"Profile differs from exact approved release: {key}")


def audit_sequence(
    sequence: str,
    native: dict[str, str],
    profile: dict[str, Any],
    baseline: dict[str, Any],
    *,
    profile_validator: ProfileValidator = validate_profile,
) -> dict[str, Any]:
    """Validate full four-copy candidates against every profile-specific fixed site.

    Args:
        sequence: Colon-separated canonical A-H mature chains.
        native: Native sequences keyed by A-H in canonical order.
        profile: Explicit named release record, never a legacy default.
        baseline: Audited 101-protected parent generation manifest.
        profile_validator: Strict profile policy, explicitly selected by the caller.

    Returns:
        Complete sequence and mapped mutations.

    Raises:
        ValueError: A tie, canonical sequence or fixed position is violated.
    """
    profile_validator(profile, baseline)
    original = precursor_from_copies(":".join(native[c] for c in "ABCDEFGH"))
    candidate = precursor_from_copies(sequence)
    mutable = mapped_positions(profile["mask"])
    changes = []
    for p, (before, after) in enumerate(zip(original, candidate, strict=True), 1):
        if before == after:
            continue
        if p not in mutable:
            raise ValueError(f"Candidate changes profile-protected precursor {p}")
        changes.append(
            {
                "family": "alpha" if p <= 232 else "beta",
                "physical_position": p if p <= 232 else p - 232,
                "merged_position": p,
                "from": before,
                "to": after,
            }
        )
    return {
        "sequence": sequence,
        "alpha_sequence": candidate[:232],
        "beta_sequence": candidate[232:],
        "mutations": changes,
        "mutation_count": len(changes),
        "profile_id": profile["profile_id"],
    }


def native_flags(
    baseline: dict[str, Any],
    profile: dict[str, Any],
    template: dict[str, Any],
    output: Path,
    *,
    profile_validator: ProfileValidator = validate_profile,
) -> list[str]:
    """Build the exact context-enabled native command with A/E-weighted ties."""
    profile_validator(profile, baseline)
    groups = profile["tied_positions"]
    return [
        "--model_type",
        "ligand_mpnn",
        "--checkpoint_ligand_mpnn",
        baseline["checkpoint"],
        "--pdb_path",
        template["pdb"],
        "--out_folder",
        str(output),
        "--redesigned_residues",
        profile["redesigned_residues"],
        "--symmetry_residues",
        "|".join(",".join(g) for g in groups),
        "--symmetry_weights",
        "|".join(["1,0,0,0"] * len(groups)),
        "--homo_oligomer",
        "0",
        "--ligand_mpnn_use_atom_context",
        "1",
        "--ligand_mpnn_use_side_chain_context",
        "1",
        "--parse_atoms_with_zero_occupancy",
        "1",
        "--batch_size",
        "1",
    ]


def write_new(path: Path, payload: Any) -> None:
    """Write one JSON artifact without replacing an earlier attempt."""
    with path.open("x") as handle:
        json.dump(payload, handle, indent=2, allow_nan=False)
        handle.write("\n")
