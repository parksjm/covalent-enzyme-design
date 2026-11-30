"""Exact final-pool identity and paired-block eligibility gates."""

from __future__ import annotations

from typing import Any
import numpy as np


def validate_final_pool(
    q: np.ndarray,
    counts: np.ndarray,
    states: list[dict[str, Any]],
    acceptance: dict[str, Any],
    expected: dict[str, int],
) -> None:
    """Require the complete source-bound final180 pool and two5ps chunks per history.

    Args:
        q: All retained raw physical coordinates in canonical history order.
        counts: Separate retained sample counts per original or new history.
        states: Exact unique history metadata and native bias definitions.
        acceptance: Accepted final all-six-new-history computational receipt.
        expected: Frozen expected final history IDs and counts.
    """
    if (
        acceptance.get("process_complete") is not True
        or acceptance.get("new_histories_included") != 6
    ):
        raise ValueError("Final all-six-history checkpoint required")
    if len(states) != 180 or len(counts) != 180 or len(expected) != 180:
        raise ValueError("Require exactly180 separate histories")
    ids = [s["state_id"] for s in states]
    if len(set(ids)) != 180 or set(ids) != set(expected):
        raise ValueError("Final history identity differs")
    if counts.dtype.kind not in "iu" or np.any(counts < 200) or np.any(counts % 100):
        raise ValueError("Every history needs at least two retained5ps chunks")
    if counts.sum() != 156000 or q.shape != (156000, 3) or not np.isfinite(q).all():
        raise ValueError("Require exact156000 finite retained frames")
    if {identity: int(n) for identity, n in zip(ids, counts, strict=True)} != expected:
        raise ValueError("Final counts differ from frozen continuation contract")
    if any(s["retained_frames"] != int(n) for s, n in zip(states, counts, strict=True)):
        raise ValueError("State/count closure failed")


def point_parity(
    reference: dict[str, Any],
    actual: dict[str, Any],
    saved_logweights: np.ndarray,
    actual_logweights: np.ndarray,
) -> dict:
    """Reject any scientific/numerical change before releasing200 full refits.

    Args:
        reference: Saved final180 computational point report.
        actual: Recomputed point from the same frozen data and original robust solver.
        saved_logweights: Exact final-pool source normalized log weights.
        actual_logweights: Recomputed normalized log weights.

    Returns:
        Maximum absolute weight and paired-projection PMF differences.
    """
    if not actual["connected"] or actual["counts"] != reference["counts"]:
        raise ValueError("Disconnected or changed point state counts")
    if (
        saved_logweights.shape != actual_logweights.shape
        or not np.isfinite(actual_logweights).all()
    ):
        raise ValueError("Point logweight shape/finite gate failed")
    weight_delta = float(np.max(np.abs(saved_logweights - actual_logweights)))
    if weight_delta > 1e-7:
        raise ValueError("Point global logweight parity failed")
    maximum = 0.0
    if set(reference["projections"]) != set(actual["projections"]):
        raise ValueError("Point projection inventory changed")
    for name in reference["projections"]:
        old = np.asarray(reference["projections"][name]["pmf"], float)
        new = np.asarray(actual["projections"][name]["pmf"], float)
        if not np.array_equal(np.isfinite(old), np.isfinite(new)):
            raise ValueError(f"Point projection support changed: {name}")
        use = np.isfinite(old)
        delta = float(np.max(np.abs(old[use] - new[use]))) if use.any() else 0.0
        maximum = max(maximum, delta)
    if maximum > 1e-7:
        raise ValueError("Point PMF parity failed")
    return dict(
        max_logweight_difference=weight_delta,
        max_pmf_difference_kcal_mol=maximum,
        tolerance=1e-7,
    )
