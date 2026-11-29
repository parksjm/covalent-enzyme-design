"""Measured-progress ordering for independent umbrella-history diagnostics."""

from __future__ import annotations

import numpy as np


def rank_histories(
    s: np.ndarray, counts: np.ndarray, ids: list[str]
) -> tuple[np.ndarray, np.ndarray]:
    """Rank histories by retained-frame median progress, tying by canonical ID.

    Args:
        s: Projected progress in unchanged history/time order.
        counts: Consecutive retained sample counts for every history.
        ids: Unique canonical history identifiers in native storage order.

    Returns:
        Source-index permutation and native-order measured medians.
    """
    if len(ids) != len(set(ids)) or len(ids) != len(counts):
        raise ValueError("Duplicate or mismatched history identities")
    if len(counts) == 0 or np.any(counts <= 0) or counts.sum() != len(s):
        raise ValueError("Invalid retained counts")
    if not np.isfinite(s).all():
        raise ValueError("Nonfinite measured progress")
    partitions = np.split(s, np.cumsum(counts)[:-1])
    medians = np.array([np.median(x) for x in partitions])
    order = np.array(sorted(range(len(ids)), key=lambda i: (medians[i], ids[i])))
    return order, medians


def permute_overlap(overlap: np.ndarray, order: np.ndarray) -> np.ndarray:
    """Apply one complete source-index permutation to both directed matrix axes."""
    n = len(order)
    if overlap.shape != (n, n) or sorted(order.tolist()) != list(range(n)):
        raise ValueError("Not a complete square-matrix permutation")
    return overlap[np.ix_(order, order)]


def raw_histograms(
    q: np.ndarray, counts: np.ndarray, grid: list[np.ndarray]
) -> tuple[list[np.ndarray], np.ndarray]:
    """Use the existing fixed3CV grid and denominator, retaining overflow loss."""
    if q.shape != (int(counts.sum()), 3) or len(grid) != 3:
        raise ValueError("Invalid raw coordinate/grid dimensions")
    hist = [
        np.histogramdd(x, bins=grid)[0] / len(x)
        for x in np.split(q, np.cumsum(counts)[:-1])
    ]
    return hist, np.array([1 - x.sum() for x in hist])


def ranked_pairs(
    order: np.ndarray,
    overlap: np.ndarray,
    medians: np.ndarray,
    ids: list[str],
    hist: list[np.ndarray],
) -> list[dict]:
    """Recompute actual new-neighbor metrics, preserving both directed overlaps."""
    permute_overlap(overlap, order)
    rows = []
    for rank, (i, j) in enumerate(zip(order[:-1], order[1:], strict=True), 1):
        rows.append(
            dict(
                pair_rank=rank,
                from_source_index=int(i),
                to_source_index=int(j),
                from_state_id=ids[i],
                to_state_id=ids[j],
                from_median_s=float(medians[i]),
                to_median_s=float(medians[j]),
                forward_Oij=float(overlap[i, j]),
                reverse_Oji=float(overlap[j, i]),
                minimum_bidirectional=float(min(overlap[i, j], overlap[j, i])),
                raw3CV_histogram_intersection=float(np.minimum(hist[i], hist[j]).sum()),
            )
        )
    return rows


def half_indices(counts: np.ndarray, late: bool) -> np.ndarray:
    """Select matched chronological halves using the established pooled algorithm."""
    if np.any(counts % 2) or np.any(counts < 2):
        raise ValueError("Matched halves require positive even retained counts")
    selected = []
    offset = 0
    for count in counts:
        half = int(count) // 2
        selected.extend(
            range(
                offset + half if late else offset,
                offset + int(count) if late else offset + half,
            )
        )
        offset += int(count)
    return np.asarray(selected, dtype=int)


def extend_grid(grid: list[np.ndarray], q: np.ndarray) -> list[np.ndarray]:
    """Extend only uniform-grid bounds, retaining every original edge and width."""
    result = []
    for j, original in enumerate(grid):
        edges = np.asarray(original)
        widths = np.diff(edges)
        if (
            len(widths) == 0
            or widths[0] <= 0
            or not np.allclose(widths, widths[0], rtol=1e-12, atol=1e-14)
        ):
            raise ValueError("Cannot extend nonuniform or invalid grid")
        width = widths[0]
        before = max(0, int(np.ceil((edges[0] - q[:, j].min()) / width)))
        after = max(0, int(np.ceil((q[:, j].max() - edges[-1]) / width)))
        result.append(
            np.concatenate(
                (
                    edges[0] - width * np.arange(before, 0, -1),
                    edges,
                    edges[-1] + width * np.arange(1, after + 1),
                )
            )
        )
    return result
