"""Descriptive chemical-state and time-correlation diagnostics for frozen US."""

from __future__ import annotations

import numpy as np


def chemical_masks(a: dict, bond: float = 1.8, proton: float = 1.3) -> dict:
    """Return operational contact states; thresholds are diagnostic, not bond orders."""
    donors = np.column_stack(
        [a[k] for k in ("r_og1_hg1", "r_nalpha_hg1", "r_nleave_hg1")]
    )
    order = np.argsort(donors, axis=1)
    nearest = order[:, 0]
    resolved = (donors.min(axis=1) < proton) & (
        np.take_along_axis(donors, order, axis=1)[:, 1] - donors.min(axis=1) > 0.15
    )
    og, nt, nl = [(nearest == j) & resolved for j in range(3)]
    co, cn = a["r_c_og1"] < bond, a["r_c_n"] < bond
    states = {
        "ES_contact": og & ~co & cn,
        "activated_nonadduct": nt & ~co & cn,
        "NtermH_adduct_contact": nt & co & cn,
        "delivered_acyl_contact": nl & co & ~cn,
    }
    states["other_or_ambiguous"] = ~np.logical_or.reduce(list(states.values()))
    return states


def correlation(x: np.ndarray, interval_ps: float = 0.05) -> dict:
    """Estimate initial-positive-pair integrated correlation and block variance ratios.

    Single-history estimates cannot diagnose unsampled modes. Variance ratios
    compare observed block-mean variance with the independent-frame expectation.
    """
    x = np.asarray(x, float)
    if len(x) < 4 or not np.isfinite(x).all():
        raise ValueError("Need four finite chronological observations")
    y = x - x.mean()
    if np.dot(y, y) < 1e-20:
        return {"constant": True, "g_initial_positive_pairs": None}
    size = 1 << (2 * len(x) - 1).bit_length()
    f = np.fft.rfft(y, size)
    ac = np.fft.irfft(f * f.conj(), size)[: len(x)]
    ac /= np.arange(len(x), 0, -1)
    ac /= ac[0]
    total = 0.0
    for lag in range(1, len(x) - 1, 2):
        pair = ac[lag] + ac[lag + 1]
        if pair <= 0:
            break
        total += pair
    g = max(1.0, 1 + 2 * total)
    result = {
        "constant": False,
        "g_initial_positive_pairs": float(g),
        "integrated_time_ps": float(g * interval_ps / 2),
        "frame_ESS_stationary_estimate": float(len(x) / g),
        "acf_5ps": float(ac[100]) if len(ac) > 100 else None,
    }
    for ps in (2.5, 5, 10, 20):
        chunk = round(ps / interval_ps)
        n = len(x) // chunk
        result[f"block_{ps:g}ps_variance_inflation"] = (
            float(
                x[: n * chunk].reshape(n, chunk).mean(axis=1).var(ddof=1)
                * chunk
                / x.var(ddof=1)
            )
            if n >= 3
            else None
        )
    return result


def histogram_intersection(x: np.ndarray, y: np.ndarray, width: float) -> float:
    """Compare normalized biased histograms on one fixed shared scalar grid."""
    if len(x) == 0 or len(y) == 0 or width <= 0:
        raise ValueError("Need nonempty samples and positive bin width")
    low = np.floor(min(x.min(), y.min()) / width) * width
    high = np.ceil(max(x.max(), y.max()) / width) * width + width
    edges = np.arange(low, high + width / 2, width)
    return float(
        np.minimum(
            np.histogram(x, edges)[0] / len(x), np.histogram(y, edges)[0] / len(y)
        ).sum()
    )


def weighted_summary(x: np.ndarray, w: np.ndarray) -> dict:
    """Describe a weighted population without claiming independent-frame errors."""
    if len(x) != len(w) or len(x) == 0 or w.sum() <= 0:
        raise ValueError("Invalid weighted sample")
    order = np.argsort(x, kind="stable")
    cdf = np.cumsum(w[order]) / w.sum()
    quant = x[order][np.searchsorted(cdf, [0.1, 0.5, 0.9])]
    return dict(
        mean=float(np.average(x, weights=w)),
        p10=float(quant[0]),
        median=float(quant[1]),
        p90=float(quant[2]),
    )
