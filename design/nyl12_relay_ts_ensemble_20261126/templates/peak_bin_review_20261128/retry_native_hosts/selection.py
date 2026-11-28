"""Select actual weighted medoids using reactive and pocket heavy geometry."""

from __future__ import annotations

import numpy as np
from scipy.spatial.distance import cdist, pdist


def heavy_features(xyz: np.ndarray, core_count: int) -> np.ndarray:
    """Encode core pair distances and equally weighted pocket-to-core distances.

    Args:
        xyz: Frames by atoms by Cartesian dimensions; heavy atoms only, core first.
        core_count: Number of explicitly identified reactive core atoms.

    Returns:
        Rigid-motion invariant features in Angstroms, with equal squared-norm
        importance for the reactive-core and local-pocket feature groups.
    """
    if xyz.ndim != 3 or xyz.shape[2] != 3 or not np.isfinite(xyz).all():
        raise ValueError("Finite frames-by-heavy-atoms-by-three coordinates required")
    if not 2 <= core_count < xyz.shape[1]:
        raise ValueError("At least two core atoms and one pocket atom required")
    core = np.asarray([pdist(frame[:core_count]) for frame in xyz])
    pocket = np.asarray(
        [cdist(frame[core_count:], frame[:core_count]).ravel() for frame in xyz]
    )
    return np.concatenate(
        [core / np.sqrt(core.shape[1]), pocket / np.sqrt(pocket.shape[1])], axis=1
    )


def weighted_medoids(
    features: np.ndarray, weights: np.ndarray, windows: np.ndarray, count: int = 3
) -> tuple[np.ndarray, np.ndarray, np.ndarray]:
    """Greedily minimize weighted distance with distinct source windows.

    Args:
        features: One heavy-geometry feature vector per actual frame.
        weights: Positive conditional statistical weights, not sampling frequencies.
        windows: Source-window identities for enforcing distinct-window medoids.
        count: Exact number of actual-frame representatives.

    Returns:
        Selected row indices, nearest-medoid cluster IDs, and full distance matrix.
        Cluster populations must be computed using original normalized weights.
    """
    weights = np.asarray(weights, dtype=float)
    if (
        features.ndim != 2
        or len(features) != len(weights)
        or len(windows) != len(weights)
        or not np.isfinite(features).all()
        or not np.isfinite(weights).all()
        or np.any(weights <= 0)
        or count < 1
        or len(np.unique(windows)) < count
    ):
        raise ValueError("Finite weighted samples in enough distinct windows required")
    weights = weights / weights.sum()
    distances = cdist(features, features)
    selected: list[int] = []
    nearest = np.full(len(weights), np.inf)
    for _ in range(count):
        costs = np.minimum(distances, nearest[:, None]).T @ weights
        if selected:
            costs[np.isin(windows, windows[selected])] = np.inf
        chosen = int(np.argmin(costs))
        selected.append(chosen)
        nearest = np.minimum(nearest, distances[:, chosen])
    # Refine actual medoids within fixed nearest clusters; preserve distinct windows.
    for _ in range(50):
        before = selected.copy()
        labels = distances[:, selected].argmin(axis=1)
        for group in range(count):
            members = np.flatnonzero(labels == group)
            other = [selected[j] for j in range(count) if j != group]
            candidates = members[~np.isin(windows[members], windows[other])]
            if not len(candidates):
                raise ValueError("Empty admissible medoid cluster")
            costs = distances[np.ix_(members, candidates)].T @ weights[members]
            selected[group] = int(candidates[np.argmin(costs)])
        if selected == before:
            chosen = np.asarray(selected)
            return chosen, distances[:, chosen].argmin(axis=1), distances
    raise ValueError("Weighted medoid refinement did not converge")
