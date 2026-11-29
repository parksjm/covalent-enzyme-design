"""Actual-s ordering must interleave cohorts and preserve equal-s snapshot ties."""

from __future__ import annotations
import numpy as np
import pytest
from ordering import stable_order


def test_actual_frame_s_interleaves_original_and_supplemental() -> None:
    """Window/cohort grouping must not override actual snapshot progress."""
    s = np.array([0.7, 0.1, 0.5, 0.2, 0.9, 0.3])
    groups = np.array(
        ["main", "main", "main", "supplement", "supplement", "supplement"]
    )
    order = stable_order(s)
    assert order.tolist() == [1, 3, 5, 2, 0, 4]
    assert groups[order].tolist() == [
        "main",
        "supplement",
        "supplement",
        "main",
        "main",
        "supplement",
    ]
    assert np.all(np.diff(s[order]) >= 0)


def test_equal_actual_s_retains_original_frame_order() -> None:
    """Equal progress values retain source order across every cohort."""
    assert stable_order(np.array([0.3, 0.1, 0.3, 0.2, 0.3, 0.1])).tolist() == [
        1,
        5,
        3,
        0,
        2,
        4,
    ]


@pytest.mark.parametrize("values", [[], [float("nan")], [float("inf")], [[0.1, 0.2]]])
def test_invalid_progress_fails_explicitly(values: list) -> None:
    """Invalid coordinates never fall back to cohort ordering."""
    with pytest.raises(ValueError):
        stable_order(np.asarray(values))
