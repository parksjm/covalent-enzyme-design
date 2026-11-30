"""Regression checks for BGP ordering and explicit illustrative initialization."""

import numpy as np
import pytest
from correct_viewer import frame_order, viewer_text


def test_true_bgp_orders_all_frames_and_finds_bound_reference() -> None:
    """A hard-coordinate order must not survive a contradictory true BGP order."""
    rows = [{"frozen_PMF_dataset_row0based": p} for p in [2, 130299, 1, 3]]
    bgp = np.zeros(130300)
    bgp[[2, 130299, 1, 3]] = [0.2, 0.1, 0.1, 0.0]
    order, initial = frame_order(rows, bgp, 130299)
    assert order.tolist() == [3, 1, 2, 0]
    assert sorted(order.tolist()) == list(range(4))
    assert initial == 1


def test_default_has_checked_bound_frame_and_explicit_all_samples_override() -> None:
    """The default jump is scoped before display with an explicit frame-zero option."""
    text = viewer_text("mol top $molid; mol on $molid; display update", 29, 2752)
    assert "set initial_frame 29" in text
    assert "all_samples}" in text
    assert "set initial_frame 0" in text
    assert text.index("set frame $initial_frame") < text.index("mol on $molid")
    assert "get frame] != $initial_frame" in text


def test_missing_candidate_fails_explicitly() -> None:
    """No guessed fallback initial frame may be accepted."""
    with pytest.raises(ValueError, match="exactly once"):
        frame_order([{"frozen_PMF_dataset_row0based": 0}], np.array([0.1]), 130299)
