"""Exact named-history stress selections without zero-count analysis states."""

from __future__ import annotations

import numpy as np

CASES = {
    "drop_original_starts": (
        "geranium_mixing6/A026_original",
        "geranium_mixing6/A028_original",
    ),
    "drop_late_starts": ("geranium_mixing6/A026_late", "geranium_mixing6/A028_late"),
    "trim_main_first35ps": ("main57/activation_full_026", "main57/activation_full_028"),
}


def select_frames(
    labels: list[str], counts: np.ndarray, case: str, trim_frames: int = 600
) -> tuple[np.ndarray, np.ndarray, np.ndarray]:
    """Select one predeclared case, preserving chronology and unrelated histories.

    Args:
        labels: Unique full source-history identifiers in frozen dataset order.
        counts: Positive per-history retained frame counts.
        case: One of the three explicitly named initialization stress cases.
        trim_frames: Number of retained frames through production35ps to remove.

    Returns:
        Original frame indices, active original state rows, and selected counts.
    """
    if len(labels) != len(counts) or len(set(labels)) != len(labels):
        raise ValueError("Unique aligned labels and counts required")
    if np.any(counts <= 0) or np.any(counts != counts.astype(int)):
        raise ValueError("Positive integer history counts required")
    if case not in CASES or any(name not in labels for name in CASES[case]):
        raise ValueError("Unknown case or missing exact full history identifier")
    if trim_frames <= 0:
        raise ValueError("Positive explicit trim count required")
    offsets = np.r_[0, np.cumsum(counts)]
    indices, rows, selected_counts = [], [], []
    for row, label in enumerate(labels):
        low, high = int(offsets[row]), int(offsets[row + 1])
        if label in CASES[case]:
            if case.startswith("drop_"):
                continue
            if high - low <= trim_frames:
                raise ValueError("Trimming must preserve positive sample count")
            low += trim_frames
        rows.append(row)
        indices.append(np.arange(low, high))
        selected_counts.append(high - low)
    return np.concatenate(indices), np.array(rows), np.array(selected_counts)
