"""Private precursor qualification and exact within-front sequence diversity."""

from __future__ import annotations

import hashlib
import json
from pathlib import Path
from typing import Any

from .ligandmpnn_pilot_audit import _pdb_sequences
from .tail_profile_gates import audit_sequence, precursor_from_copies


def hamming(left: str, right: str) -> int:
    """Count exact precursor substitutions, rejecting unequal sequence lengths."""
    return sum(a != b for a, b in zip(left, right, strict=True))


def diverse_order(
    rows: list[dict[str, Any]], sequences: dict[str, str]
) -> list[dict[str, Any]]:
    """Greedily maximize nearest selected sequence distance within Pareto fronts.

    Args:
        rows: Structurally ranked designs with integer Pareto fronts.
        sequences: Private canonical precursor sequences keyed by candidate.

    Returns:
        Deterministic order preserving fronts; structural order breaks ties.
    """
    selected = []
    for front in sorted({r["pareto_front"] for r in rows}):
        remaining = [r for r in rows if r["pareto_front"] == front]
        while remaining:
            chosen = (
                remaining[0]
                if not selected
                else max(
                    remaining,
                    key=lambda r: min(
                        hamming(sequences[r["candidate"]], sequences[s["candidate"]])
                        for s in selected
                    ),
                )
            )
            selected.append(chosen)
            remaining.remove(chosen)
    return selected


def qualify_pool(
    result: dict[str, Any], pool_path: Path, manifest_path: Path
) -> dict[str, Any]:
    """Audit fixed positions and four-copy ties without publishing sequences.

    Args:
        result: Mutable structural-ranking result.
        pool_path: Private sequence pool with candidate_id and profile_ids.
        manifest_path: Exact approved generation profiles and baseline.

    Returns:
        Private-data hashes, qualification summary and diverse public panel rows.

    Raises:
        ValueError: Any sequence violates its profile, ties or declared identity.
    """
    manifest = json.loads(manifest_path.read_text())
    native_path = Path(manifest["baseline"]["templates"][0]["pdb"])
    native = _pdb_sequences(native_path)
    sequences = {}
    mutation_counts = {}
    for record in json.loads(pool_path.read_text()):
        candidate = record["candidate_id"]
        if candidate in sequences:
            raise ValueError(f"Duplicate private candidate {candidate}")
        if not record["profile_ids"]:
            raise ValueError("No approved sequence profile")
        audits = [
            audit_sequence(
                record["sequence"],
                native,
                manifest["profiles"][profile],
                manifest["baseline"],
            )
            for profile in record["profile_ids"]
        ]
        sequences[candidate] = precursor_from_copies(record["sequence"])
        mutation_counts[candidate] = audits[0]["mutation_count"]
    for row in result["ranked"] + result["rejections"]:
        candidate = row["candidate"]
        if candidate not in sequences:
            raise ValueError(f"Candidate missing private sequence: {candidate}")
        if (
            row["actual_substitutions"] is not None
            and int(row["actual_substitutions"]) != mutation_counts[candidate]
        ):
            raise ValueError("Sequence mutation count disagrees with ranking identity")
        row["protection_status"] = "passed_profile_fixed_sites_and_four_copy_ties"
        row["structural_eligible"] = (
            row["state"] == "complete" and row["pose_recovered"]
        )
        row["experimental_eligible"] = False
        row["nomination_status"] = (
            "requires_PI_review_and_experimental_maturation_activity_checks"
        )
    ordered = diverse_order(result["ranked"], sequences)
    paths = [
        pool_path,
        manifest_path,
        native_path,
        Path(__file__),
        Path(__file__).with_name("tail_profile_gates.py"),
        Path(__file__).with_name("ligandmpnn_pilot_audit.py"),
    ]
    result["limitations"] = [
        x
        for x in result["limitations"]
        if not x.startswith("Protection evidence absent")
    ]
    return {
        "sequence_count": len(sequences),
        "precursor_length": len(next(iter(sequences.values()))),
        "sequence_sha256": {
            name: hashlib.sha256(seq.encode()).hexdigest()
            for name, seq in sequences.items()
        },
        "source_sha256": {
            str(path.resolve()): hashlib.sha256(path.read_bytes()).hexdigest()
            for path in paths
        },
        "protection_accepted": True,
        "diversity_method": "exact_Hamming_greedy_farthest_first_within_Pareto_fronts",
        "panels": {str(size): ordered[:size] for size in (12, 24, 48)},
    }
