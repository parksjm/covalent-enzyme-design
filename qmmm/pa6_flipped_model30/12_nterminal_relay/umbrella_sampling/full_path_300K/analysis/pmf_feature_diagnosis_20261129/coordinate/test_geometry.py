"""Tests of diagnostic math, including tiny MBAR mass and fixed contrasts."""

import numpy as np
import pytest

from geometry import (
    KT,
    corner_geometry,
    feature_contrast,
    histogram,
    normalized_weights,
    summarize_support,
    weighted_quantiles,
)


def test_weight_normalization_and_invalid() -> None:
    """Normalize large log offsets and reject invalid dimensionality."""
    assert normalized_weights(np.log([1.0, 3.0])).tolist() == pytest.approx(
        [0.25, 0.75]
    )
    for values in [np.zeros((2, 2)), np.array([np.nan])]:
        with pytest.raises(ValueError):
            normalized_weights(values)


def test_tiny_mass_is_retained_and_unsupported_explicit() -> None:
    """Avoid cumulative histogram cancellation across 22 orders of magnitude."""
    result = histogram(
        np.array([0.0, 1.0, 1.1, 3.0]),
        np.array([1.0, 1e-22, 1e-22, 0.1]),
        np.arange(4),
        0.5,
    )
    assert result["mass"][1] == pytest.approx(2e-22, rel=1e-12, abs=0)
    assert result["pmf"][1] == pytest.approx(-KT * np.log(2e-22))
    assert result["ess"][1] == pytest.approx(2)
    assert result["counts"].tolist() == [1, 2, 1]
    empty = histogram(np.array([0.2, 4]), np.array([0.9, 0.1]), np.arange(4), 0.5)
    assert np.isnan(empty["pmf"][1])
    assert empty["outside_mass"] == pytest.approx(0.1)
    with pytest.raises(ValueError, match="reference"):
        histogram(np.array([0.2]), np.array([1]), np.arange(4), 1.5)


def test_corner_geometry_right_angle_and_degenerate() -> None:
    """Recover physical turn angles and reject zero-length segments."""
    arc, angle = corner_geometry(np.array([[0, 0, 0], [1, 0, 0], [1, 1, 0]]))
    assert arc.tolist() == [0, 0.5, 1]
    assert angle[1] == pytest.approx(90)
    with pytest.raises(ValueError):
        corner_geometry(np.zeros((3, 3)))


def test_support_ess_lineage_and_empty() -> None:
    """Distinguish weight ESS from source-history concentration."""
    w = np.array([0.1, 0.2, 0.7])
    result = summarize_support(
        np.array([True, True, False]), w, np.array([0, 0, 1]), ["a", "b"]
    )
    assert result["ess"] == pytest.approx(1.8)
    assert result["maximum_frame_fraction"] == pytest.approx(2 / 3)
    assert result["histories"] == [{"state_id": "a", "fraction": 1.0}]
    assert result["source_history_effective_count"] == pytest.approx(1)
    assert (
        summarize_support(np.zeros(3, bool), w, np.array([0, 0, 1]), ["a", "b"])["ess"]
        is None
    )


def test_fixed_feature_contrast_and_paired_interval() -> None:
    """Use fixed bins, preserving covariance within each stored paired draw."""
    centers = np.array([0.0, 0.25, 0.5, 0.75])
    pmf = np.array([0.0, 2.0, 0.0, -1])
    assert feature_contrast(centers, pmf, 0.25, 0, 0.5)["contrast_kcal_mol"] == 2
    result = feature_contrast(centers, np.tile(pmf, (200, 1)), 0.25, 0, 0.5)
    assert result["lower_95"] == result["upper_95"] == 2


def test_weighted_quantiles_sort_values() -> None:
    """Weighted quantiles follow values independent of input order."""
    assert weighted_quantiles(
        np.array([2, 1, 3]), np.array([1, 1, 2]), (0.25, 0.5, 1)
    ) == [1, 2, 3]
