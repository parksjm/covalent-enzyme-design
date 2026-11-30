"""Prospective matched interface co-design profiles with explicit policy gates."""

from __future__ import annotations

import copy
from typing import Any

from .prospective_tail_masks import UNIVERSE, build_profiles
from .tail_profile_gates import audit_sequence, validate_baseline

CORE14 = frozenset({1, 113, 156, 186, *range(230, 235), *range(272, 277)})
SAMPLES_PER_PARENT = {"core14": 8, "combined91": 4}
PARENT_INDICES = (0, 2)


def build_expansion_profiles(baseline: dict[str, Any]) -> dict[str, dict[str, Any]]:
    """Build prospective core14 and existing combined91 comparison policies.

    Args:
        baseline: Audited historical 101-fixed generation manifest.

    Returns:
        Strict prospective profiles. Preparation does not authorize generation.
    """
    validate_baseline(baseline)
    combined = build_profiles(baseline)["combined"]
    if not CORE14 <= set(combined["protected_precursor_positions"]):
        raise ValueError("Baseline does not retain every core14 position")
    profiles = {}
    for name, protected in (
        ("core14", CORE14),
        ("combined91", frozenset(combined["protected_precursor_positions"])),
    ):
        mutable = UNIVERSE - protected
        mask = {
            "alpha": sorted(p for p in mutable if p <= 232),
            "beta": sorted(p - 232 for p in mutable if p > 232),
        }
        groups = [
            [f"{chain}{p}" for chain in chains]
            for family, chains in (("alpha", "ABCD"), ("beta", "EFGH"))
            for p in mask[family]
        ]
        profile = copy.deepcopy(combined)
        profile.update(
            profile_id=name,
            status="prospective_requires_explicit_PI_mask_release",
            mask=mask,
            tied_positions=groups,
            redesigned_residues=" ".join(p for group in groups for p in group),
            protected_precursor_positions=sorted(protected),
            retained_required_precursor_positions=sorted(CORE14),
            released_precursor_positions=sorted(
                set(combined["released_precursor_positions"])
                | (set(combined["protected_precursor_positions"]) - protected)
            ),
            released_interface_precursor_positions=sorted(
                set(combined["protected_precursor_positions"]) - protected
            ),
            counts={
                "fixed": len(protected),
                "mutable": len(mutable),
                "mutable_alpha": len(mask["alpha"]),
                "mutable_beta": len(mask["beta"]),
                "mutable_across_four_copies": 4 * len(mutable),
            },
        )
        profiles[name] = profile
    if len(profiles["core14"]["released_interface_precursor_positions"]) != 77:
        raise ValueError("Require exactly 77 explicitly released interface positions")
    return profiles


def validate_expansion_profile(
    profile: dict[str, Any], baseline: dict[str, Any]
) -> None:
    """Reject any difference from the complete explicit prospective profile.

    Args:
        profile: Exact named expansion profile, including complete four-copy ties.
        baseline: Audited historical generation manifest.
    """
    expected = build_expansion_profiles(baseline)[profile["profile_id"]]
    if profile != expected:
        raise ValueError("Expansion profile differs from exact prospective policy")


def audit_expansion_sequence(
    sequence: str,
    native: dict[str, str],
    profile: dict[str, Any],
    baseline: dict[str, Any],
) -> dict[str, Any]:
    """Validate complete candidate sequence and ties against an explicit profile.

    Args:
        sequence: Colon-separated canonical mature A-H chains.
        native: Original native sequences keyed by A-H.
        profile: Exact expansion policy, independent of legacy tail policies.
        baseline: Audited historical generation manifest.

    Returns:
        Full sequence, mutation mapping and exact profile identity.
    """
    return audit_sequence(
        sequence,
        native,
        profile,
        baseline,
        profile_validator=validate_expansion_profile,
    )
