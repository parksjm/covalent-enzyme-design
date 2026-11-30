"""Verify deterministic selection and explicit invalid-input failures."""

import numpy as np
import pytest
from select_frames import select_frames


def test_selection_ties_and_native_progress_order() -> None:
    """Rank by target distance, break exact ties by pool ID, sort by BGP."""
    pool = np.array([30, 20, 10, 40])
    bgp = np.array([0.3, 0.1, 0.2, 1.0])
    d = np.zeros((4, 5))
    result, scores, bins = select_frames(
        pool, bgp, d, np.array([0.0, 0.5, 1.0]), np.zeros((2, 5)), np.ones(5), 2
    )
    assert result.tolist() == [1, 2, 3]
    assert scores.tolist() == [0.0] * 4
    assert bins.tolist() == [0, 0, 0, 1]


@pytest.mark.parametrize(
    "issue", ["empty", "scale", "bounds", "nonfinite", "shape", "target"]
)
def test_invalid_inputs_fail(issue: str) -> None:
    """Reject incomplete bins and inputs without substituting fallbacks."""
    pool = np.array([1, 2])
    bgp = np.array([0.1, 0.7])
    d = np.zeros((2, 5))
    edges = np.array([0.0, 0.5, 1.0])
    targets = np.zeros((2, 5))
    scale = np.ones(5)
    if issue == "empty":
        bgp[1] = 0.2
    if issue == "scale":
        scale[0] = 0
    if issue == "bounds":
        bgp[0] = -1
    if issue == "nonfinite":
        d[0, 0] = np.nan
    if issue == "shape":
        d = np.zeros((2, 4))
    if issue == "target":
        targets = np.zeros((2, 4))
    with pytest.raises(ValueError):
        select_frames(pool, bgp, d, edges, targets, scale)
