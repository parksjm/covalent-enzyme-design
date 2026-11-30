"""Strict, position-mapped recovery of tied mature Nyl12 design sequences."""

from __future__ import annotations

from collections import Counter
from collections.abc import Mapping, Sequence

AMINO_ACIDS = frozenset("ACDEFGHIKLMNPQRSTVWY")


def precursor_from_copies(sequence: str) -> str:
    """Validate A–D alpha (232 aa), E–H beta (96 aa) and four-copy ties.

    Args:
        sequence: Eight colon-separated chains in canonical A–H order.

    Returns:
        One 328-residue precursor in canonical positional order.

    Raises:
        ValueError: Chain lengths, alphabet or sequence ties are invalid.
    """
    chains = sequence.split(":")
    if len(chains) != 8 or [len(s) for s in chains] != [232] * 4 + [96] * 4:
        raise ValueError("Expected four 232-aa alpha and four 96-aa beta chains")
    if any(set(s) - AMINO_ACIDS for s in chains):
        raise ValueError("Noncanonical amino acid in sequence")
    if len(set(chains[:4])) != 1 or len(set(chains[4:])) != 1:
        raise ValueError("Four-copy sequence ties violated")
    return chains[0] + chains[4]


def mapped_positions(mask: Mapping[str, Sequence[int]]) -> set[int]:
    """Validate an explicit alpha/beta-local mutable mask and map to precursor.

    Args:
        mask: Alpha and beta arrays of unique one-based integer positions.

    Returns:
        Mutable positions in one-based precursor numbering.

    Raises:
        ValueError: Keys, positions or uniqueness are invalid.
    """
    if set(mask) != {"alpha", "beta"}:
        raise ValueError("Mask must specify alpha and beta")
    result = set()
    for family, length, offset in [("alpha", 232, 0), ("beta", 96, 232)]:
        values = mask[family]
        if len(values) != len(set(values)) or any(
            type(p) is not int or not 1 <= p <= length for p in values
        ):
            raise ValueError(f"Invalid {family} position map")
        result.update(p + offset for p in values)
    if not result or len(result) == 328:
        raise ValueError("Require nonempty mutable and protected position sets")
    return result


def analyze_recovery(
    reference: str, samples: Sequence[Mapping[str, object]], mutable: set[int]
) -> dict[str, object]:
    """Measure sequence identity without inflating mutable recovery by fixed sites.

    Args:
        reference: Validated canonical 328-aa wild-type precursor.
        samples: Records with candidate_id and eight-chain sequence fields.
        mutable: One-based precursor positions permitted to mutate.

    Returns:
        Candidate, per-position and aggregate identity/recovery records.

    Raises:
        ValueError: Reference, mapping, sample identifiers or sequences are invalid.
    """
    if len(reference) != 328 or set(reference) - AMINO_ACIDS:
        raise ValueError("Reference must contain 328 canonical amino acids")
    if not mutable or any(type(p) is not int or not 1 <= p <= 328 for p in mutable):
        raise ValueError("Invalid mutable precursor position map")
    all_positions = set(range(1, 329))
    protected = all_positions - mutable
    if not protected or not samples:
        raise ValueError("Require protected positions and at least one sample")
    groups = {"full": all_positions, "mutable": mutable, "protected": protected}
    for family, positions in [
        ("alpha", set(range(1, 233))),
        ("beta", set(range(233, 329))),
    ]:
        groups[family] = positions
        groups[f"{family}_mutable"] = positions & mutable
        groups[f"{family}_protected"] = positions & protected
    candidates, sequences, identifiers = [], [], set()
    for sample in samples:
        identifier = str(sample["candidate_id"])
        if identifier in identifiers:
            raise ValueError("Duplicate candidate identifier")
        identifiers.add(identifier)
        sequence = precursor_from_copies(str(sample["sequence"]))
        for key, expected in [
            ("alpha_sequence", sequence[:232]),
            ("beta_sequence", sequence[232:]),
        ]:
            if key in sample and sample[key] != expected:
                raise ValueError(f"{identifier}: {key} disagrees with native copies")
        mutated = {p for p in all_positions if sequence[p - 1] != reference[p - 1]}
        if "mutation_count" in sample and sample["mutation_count"] != len(mutated):
            raise ValueError(f"{identifier}: mutation count/map mismatch")
        row = {
            "candidate_id": identifier,
            "parent": sample.get("parent"),
            "four_copy_ties": True,
            "mutation_positions": sorted(mutated),
        }
        for name, positions in groups.items():
            mutations = len(mutated & positions)
            row[f"{name}_positions"] = len(positions)
            row[f"{name}_mutations"] = mutations
            row[f"{name}_identity_pct"] = (
                100 * (len(positions) - mutations) / len(positions)
                if positions
                else None
            )
        candidates.append(row)
        sequences.append(sequence)
    per_position = []
    for p in range(1, 329):
        counts = dict(sorted(Counter(s[p - 1] for s in sequences).items()))
        per_position.append(
            {
                "position": p,
                "family": "alpha" if p <= 232 else "beta",
                "local_position": p if p <= 232 else p - 232,
                "wild_type": reference[p - 1],
                "mutable": p in mutable,
                "counts": counts,
                "frequencies": {a: n / len(samples) for a, n in counts.items()},
                "recovery_pct": 100 * counts.get(reference[p - 1], 0) / len(samples),
            }
        )
    return {
        "reference": reference,
        "sample_count": len(samples),
        "denominators": {k: len(v) for k, v in groups.items()},
        "mutable_positions": sorted(mutable),
        "protected_positions": sorted(protected),
        "candidates": candidates,
        "per_position": per_position,
        "acceptance": {
            "four_copy_ties": True,
            "protected_retained": all(
                r["protected_mutations"] == 0 for r in candidates
            ),
        },
        "summary": {
            name: {
                "min_identity_pct": min(r[f"{name}_identity_pct"] for r in candidates),
                "max_identity_pct": max(r[f"{name}_identity_pct"] for r in candidates),
                "mean_identity_pct": sum(r[f"{name}_identity_pct"] for r in candidates)
                / len(samples),
            }
            for name, positions in groups.items()
            if positions
        },
    }
