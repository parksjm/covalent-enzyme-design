"""Select cached native frames nearest explicitly supplied conditional targets."""

from __future__ import annotations

import numpy as np


def select_frames(
    pool_ids: np.ndarray,
    bgp: np.ndarray,
    distances: np.ndarray,
    edges: np.ndarray,
    medians: np.ndarray,
    scale: np.ndarray,
    count: int = 3,
) -> tuple[np.ndarray, np.ndarray, np.ndarray]:
    """Rank independently within fixed bins with reproducible pool-ID ties.

    Args:
        pool_ids: Frozen full-pool row identities of cached frames.
        bgp: True BGP progress for cached frames.
        distances: Five physical distances for cached frames, in Angstrom.
        edges: Fixed conditional-target bin edges.
        medians: Full-pool weighted conditional median distances per bin.
        scale: Fixed positive standardization distances in Angstrom.
        count: Maximum frames per occupied bin.

    Returns:
        Selected cached indices sorted by BGP, all scores and bin indices.
    """
    if count < 1 or distances.shape != (len(pool_ids), 5):
        raise ValueError("Invalid candidate shape or count")
    if medians.shape != (len(edges) - 1, 5) or scale.shape != (5,):
        raise ValueError("Invalid conditional target shape")
    if np.any(scale <= 0) or np.any(np.diff(edges) <= 0):
        raise ValueError("Scales and increasing bin widths must be positive")
    if not all(np.isfinite(x).all() for x in [bgp, distances, edges, medians, scale]):
        raise ValueError("Nonfinite selection input")
    bins = np.searchsorted(edges, bgp, side="right") - 1
    bins[bgp == edges[-1]] = len(edges) - 2
    if np.any((bins < 0) | (bins >= len(medians))):
        raise ValueError("Candidate outside explicit target bins")
    scores = np.sum(((distances - medians[bins]) / scale) ** 2, axis=1)
    selected = []
    for b in range(len(medians)):
        candidates = np.flatnonzero(bins == b)
        if not len(candidates):
            raise ValueError(f"No native cached sample in BGP bin {b}")
        ranking = np.lexsort((pool_ids[candidates], scores[candidates]))
        selected.extend(candidates[ranking[:count]].tolist())
    chosen = np.asarray(selected, int)
    return chosen[np.lexsort((pool_ids[chosen], bgp[chosen]))], scores, bins
