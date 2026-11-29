"""Numerical tests for states, boundaries, correlations and weighted summaries."""

import numpy as np
import pytest

from metrics import (
    chemical_masks,
    correlation,
    histogram_intersection,
    weighted_summary,
)


def test_states_partition_and_thresholds() -> None:
    """Separate four contact inventories and explicitly retain shared protons."""
    a = dict(
        r_og1_hg1=np.array([1, 2, 2, 3, 1.1]),
        r_nalpha_hg1=np.array([2, 1, 1, 2, 1.15]),
        r_nleave_hg1=np.array([3, 3, 3, 1, 3]),
        r_c_og1=np.array([3, 3, 1.5, 1.5, 3]),
        r_c_n=np.array([1.4, 1.4, 1.5, 2.5, 1.4]),
    )
    masks = chemical_masks(a)
    assert all(mask[j] for j, mask in enumerate(masks.values()))
    assert np.all(np.sum(list(masks.values()), axis=0) == 1)
    assert chemical_masks(a, bond=1.4)["other_or_ambiguous"].all()


def test_correlation_stationary_and_slow() -> None:
    """Independent noise has shorter correlation than a persistent process."""
    rng = np.random.default_rng(71)
    fast = rng.normal(size=2000)
    slow = np.zeros(2000)
    for i in range(1, len(slow)):
        slow[i] = 0.99 * slow[i - 1] + fast[i]
    assert correlation(fast)["g_initial_positive_pairs"] < 2
    assert correlation(slow)["g_initial_positive_pairs"] > 50
    assert correlation(slow)["block_5ps_variance_inflation"] > 10
    assert correlation(np.ones(10))["constant"]
    with pytest.raises(ValueError):
        correlation(np.ones(2))


def test_distribution_metrics() -> None:
    """Histogram overlap and weighted quantiles honor weights and disjointness."""
    x = np.array([0.0, 0.01, 0.02])
    assert histogram_intersection(x, x, 0.1) == 1
    assert histogram_intersection(x, x + 3, 0.1) == 0
    summary = weighted_summary(x, np.array([0.01, 0.01, 0.98]))
    assert summary["median"] == 0.02
    assert summary["mean"] > 0.019
    with pytest.raises(ValueError):
        histogram_intersection(x, x, 0)
    with pytest.raises(ValueError):
        weighted_summary(x, np.zeros(3))
