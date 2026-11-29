"""Read-only diagnostics of piecewise path coordinates and weighted support."""

from __future__ import annotations

from typing import Any

import numpy as np
from scipy.special import logsumexp

KT = 0.00198720425864083 * 300


def normalized_weights(logweights: np.ndarray) -> np.ndarray:
    """Return finite normalized probabilities from unnormalized log weights.

    Args:
        logweights: One-dimensional finite log probabilities.

    Returns:
        Normalized probabilities in the same order.
    """
    if logweights.ndim != 1 or not np.isfinite(logweights).all():
        raise ValueError("Finite one-dimensional logweights required")
    return np.exp(logweights - logsumexp(logweights))


def weighted_quantiles(
    values: np.ndarray, weights: np.ndarray, probabilities: tuple = (0.1, 0.5, 0.9)
) -> list[float]:
    """Return deterministic weighted empirical quantiles.

    Args:
        values: Finite observations.
        weights: Corresponding nonnegative weights with positive total.
        probabilities: Cumulative probabilities to report.

    Returns:
        Weighted quantiles in the requested order.
    """
    order = np.argsort(values, kind="stable")
    cdf = np.cumsum(weights[order]) / weights.sum()
    return np.interp(probabilities, cdf, values[order]).tolist()


def summarize_support(
    mask: np.ndarray, weights: np.ndarray, states: np.ndarray, labels: list[str]
) -> dict[str, Any]:
    """Describe support without equating weight ESS with temporal independence.

    Args:
        mask: Selected configurations.
        weights: Global normalized MBAR probabilities.
        states: Per-frame source-history index.
        labels: Source-history identifiers.

    Returns:
        Counts, global mass, weight ESS, dominant weights and source fractions.
    """
    local = weights[mask]
    if not len(local) or local.sum() <= 0:
        return {"frames": int(mask.sum()), "mass": 0.0, "ess": None}
    mass = local.sum()
    by_state = np.bincount(states[mask], weights=local, minlength=len(labels)) / mass
    order = np.argsort(by_state)[::-1]
    return {
        "frames": int(mask.sum()),
        "mass": float(mass),
        "ess": float(mass**2 / np.sum(local**2)),
        "maximum_frame_fraction": float(local.max() / mass),
        "source_history_effective_count": float(1 / np.sum(by_state**2)),
        "histories": [
            {"state_id": labels[i], "fraction": float(by_state[i])}
            for i in order
            if by_state[i] > 0
        ],
    }


def histogram(
    values: np.ndarray, weights: np.ndarray, edges: np.ndarray, reference: float
) -> dict[str, Any]:
    """Return an unsmoothed density PMF with explicit mass overflow.

    Args:
        values: Coordinate values.
        weights: Global probabilities.
        edges: Fixed diagnostic edges.
        reference: Coordinate locating the additive-zero bin.

    Returns:
        Histogram arrays with unsupported cells represented by NaN.
    """
    index = np.searchsorted(edges, values, side="right") - 1
    index[values == edges[-1]] = len(edges) - 2
    valid = (index >= 0) & (index < len(edges) - 1)
    mass = np.bincount(index[valid], weights=weights[valid], minlength=len(edges) - 1)
    counts = np.bincount(index[valid], minlength=len(edges) - 1)
    square = np.bincount(
        index[valid], weights=weights[valid] ** 2, minlength=len(edges) - 1
    )
    density = mass / np.diff(edges)
    ref = np.searchsorted(edges, reference, side="right") - 1
    pmf = np.full(len(mass), np.nan)
    ess = np.full(len(mass), np.nan)
    good = mass > 0
    if not 0 <= ref < len(mass) or not good[ref]:
        raise ValueError("Unsupported additive reference bin")
    pmf[good] = -KT * np.log(density[good] / density[ref])
    ess[good] = mass[good] ** 2 / square[good]
    return dict(
        centers=(edges[:-1] + edges[1:]) / 2,
        pmf=pmf,
        mass=mass,
        counts=counts,
        ess=ess,
        outside_mass=float(weights.sum() - mass.sum()),
    )


def corner_geometry(path: np.ndarray) -> tuple[np.ndarray, np.ndarray]:
    """Return normalized arclengths and internal turning angles in degrees.

    Args:
        path: Ordered distinct neighboring reference points in Angstrom.

    Returns:
        Node arclengths and angles, with undefined endpoint angles as NaN.
    """
    vectors = np.diff(path, axis=0)
    lengths = np.linalg.norm(vectors, axis=1)
    if np.any(lengths <= 0):
        raise ValueError("Degenerate path")
    arc = np.r_[0, np.cumsum(lengths)] / lengths.sum()
    tangent = vectors / lengths[:, None]
    angles = np.r_[
        np.nan,
        np.degrees(np.arccos(np.clip(np.sum(tangent[:-1] * tangent[1:], 1), -1, 1))),
        np.nan,
    ]
    return arc, angles


def feature_contrast(
    centers: np.ndarray, pmf: np.ndarray, peak: float, left: float, right: float
) -> dict[str, float]:
    """Return a fixed three-bin peak contrast against linear neighbor interpolation.

    Args:
        centers: Fixed bin centers.
        pmf: PMF values, optionally stacked bootstrap draws.
        peak: Fixed middle-bin center.
        left: Fixed left-bin center.
        right: Fixed right-bin center.

    Returns:
        Middle-minus-interpolated-endpoint contrast or bootstrap interval.
    """
    i, a, b = [int(np.argmin(abs(centers - x))) for x in (peak, left, right)]
    fraction = (centers[i] - centers[a]) / (centers[b] - centers[a])
    difference = pmf[..., i] - ((1 - fraction) * pmf[..., a] + fraction * pmf[..., b])
    if np.ndim(difference) == 0:
        return {"contrast_kcal_mol": float(difference)}
    return dict(
        zip(
            ("lower_95", "median", "upper_95"),
            np.nanpercentile(difference, [2.5, 50, 97.5]).tolist(),
            strict=True,
        )
    )
