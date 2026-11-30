"""Bind generated genotypes to exact exploratory profile acceptance evidence."""

from __future__ import annotations

import hashlib
import json
from pathlib import Path
from typing import Any

from .ligandmpnn_pilot_audit import _pdb_sequences
from .tail_profile_gates import audit_sequence, digest, verify_hashes, write_new


def sequence_digest(sequence: str) -> str:
    """Hash an exact canonical sequence string encoded as UTF-8."""
    return hashlib.sha256(sequence.encode()).hexdigest()


def candidate_receipt(
    candidate: dict[str, Any],
    manifest: dict[str, Any],
    native: dict[str, str],
    source_pool: Path,
    source_acceptance: Path,
) -> dict[str, Any]:
    """Validate every retained arm and bind acceptance to exact genotype hashes.

    Args:
        candidate: One globally deduplicated native generation record.
        manifest: Frozen explicit-profile generation preparation manifest.
        native: Canonical native A-H family sequences.
        source_pool: Original deduplicated generation pool.
        source_acceptance: Accepted generation scientific receipt.

    Returns:
        Accepted candidate receipt with per-profile and source bindings.
    """
    validations = []
    for profile_id in candidate["profile_ids"]:
        profile = manifest["profiles"][profile_id]
        checked = audit_sequence(
            candidate["sequence"], native, profile, manifest["baseline"]
        )
        if (
            checked["alpha_sequence"] != candidate["alpha_sequence"]
            or checked["beta_sequence"] != candidate["beta_sequence"]
        ):
            raise ValueError("Candidate chain fields disagree with canonical copies")
        validations.append(
            {
                "profile_id": profile_id,
                "mask_count": profile["counts"]["mutable"],
                "protected_count": profile["counts"]["fixed"],
                "four_copy_ties": True,
                "protected_retained": True,
            }
        )
    if not validations:
        raise ValueError("Candidate lacks explicit generation profile lineage")
    return {
        "accepted": True,
        "candidate_id": candidate["candidate_id"],
        "profile_ids": candidate["profile_ids"],
        "alpha_sequence_sha256": sequence_digest(candidate["alpha_sequence"]),
        "beta_sequence_sha256": sequence_digest(candidate["beta_sequence"]),
        "sequence_sha256": sequence_digest(candidate["sequence"]),
        "source_pool": {
            "path": str(source_pool.resolve()),
            "sha256": digest(source_pool),
        },
        "source_generation_acceptance": {
            "path": str(source_acceptance.resolve()),
            "sha256": digest(source_acceptance),
        },
        "profile_validation": validations,
        "source_sha256": {
            **manifest["source_sha256"],
            str(source_pool.resolve()): digest(source_pool),
            str(source_acceptance.resolve()): digest(source_acceptance),
            **{
                str(Path(__file__).with_name(n).resolve()): digest(
                    Path(__file__).with_name(n)
                )
                for n in (
                    "tail_profile_receipts.py",
                    "tail_profile_gates.py",
                    "design_sequence_recovery.py",
                    "prospective_tail_masks.py",
                    "ligandmpnn_pilot_audit.py",
                    "nyl12_sequence_protection.py",
                    "__init__.py",
                )
            },
        },
    }


def write_receipts(manifest_path: Path, generation: Path, output: Path) -> None:
    """Write a new accepted-candidate receipt bundle after all native gates pass."""
    manifest = json.loads(manifest_path.read_text())
    verify_hashes(manifest["source_sha256"])
    source_acceptance = generation / "scientific_acceptance.json"
    acceptance = json.loads(source_acceptance.read_text())
    if (
        acceptance["accepted"] is not True
        or acceptance["raw_count"] != 48
        or acceptance["manifest_sha256"] != digest(manifest_path)
    ):
        raise ValueError("Generation acceptance does not bind this finite manifest")
    pool_path = generation / "deduplicated_pool.json"
    pool = json.loads(pool_path.read_text())
    if len(pool) != acceptance["unique_count"]:
        raise ValueError("Accepted unique genotype count differs from source pool")
    native = _pdb_sequences(Path(manifest["baseline"]["templates"][0]["pdb"]))
    receipts = [
        candidate_receipt(c, manifest, native, pool_path, source_acceptance)
        for c in pool
    ]
    output.mkdir(parents=True, exist_ok=False)
    index = {}
    for receipt in receipts:
        path = output / f"{receipt['candidate_id']}.json"
        write_new(path, receipt)
        index[receipt["candidate_id"]] = {
            "path": str(path.resolve()),
            "sha256": digest(path),
        }
    write_new(
        output / "manifest.json",
        {
            "accepted": True,
            "candidate_count": len(receipts),
            "candidate_receipts": index,
            "source_pool_sha256": digest(pool_path),
            "source_generation_acceptance_sha256": digest(source_acceptance),
            "receipt_source_sha256": {
                str(Path(__file__).resolve()): digest(Path(__file__))
            },
        },
    )
