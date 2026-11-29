"""Regression tests for measured ordering, directed matrices and actual new pairs."""

import numpy as np
import pytest
from ordered_data import (
    half_indices,
    permute_overlap,
    rank_histories,
    ranked_pairs,
    raw_histograms,
)


def test_medians_tie_by_id_and_preserve_inputs() -> None:
    """Native storage order and chronology remain unchanged during ranking."""
    s = np.array([0.9, 0.1, 0.25, 0.25, 0.5, 0.0])
    original = s.copy()
    order, medians = rank_histories(s, np.array([2, 2, 2]), ["z", "b", "a"])
    np.testing.assert_array_equal(order, [2, 1, 0])
    np.testing.assert_allclose(medians, [0.5, 0.25, 0.25])
    np.testing.assert_array_equal(s, original)


@pytest.mark.parametrize(
    "counts,ids,s",
    [
        (np.array([1, 1]), ["a", "a"], [0.0, 1.0]),
        (np.array([1]), ["a", "b"], [0.0]),
        (np.array([0]), ["a"], []),
        (np.array([2]), ["a"], [0.0]),
        (np.array([1]), ["a"], [np.nan]),
    ],
)
def test_reject_invalid_ranking(
    counts: np.ndarray, ids: list[str], s: list[float]
) -> None:
    """Missing, duplicate and invalid scientific inputs fail explicitly."""
    with pytest.raises(ValueError):
        rank_histories(np.array(s), counts, ids)


def test_matrix_permutation_preserves_directed_entries() -> None:
    """Both axes use the same order and asymmetric values retain identity."""
    matrix = np.arange(9).reshape(3, 3)
    order = np.array([2, 0, 1])
    actual = permute_overlap(matrix, order)
    np.testing.assert_array_equal(
        actual[np.ix_(np.argsort(order), np.argsort(order))], matrix
    )
    np.testing.assert_allclose(
        np.sort(np.linalg.eigvals(actual)),
        np.sort(np.linalg.eigvals(matrix)),
        atol=1e-12,
    )
    with pytest.raises(ValueError):
        permute_overlap(matrix, np.array([1, 1, 2]))
    with pytest.raises(ValueError):
        permute_overlap(np.ones((2, 3)), np.arange(3))


def test_actual_ranked_pairs_use_new_neighbors() -> None:
    """A new order requires1→3 and3→2 metrics, not old1→2 and2→3."""
    matrix = np.arange(9).reshape(3, 3) / 10
    hist = [np.array([1.0, 0.0]), np.array([0.0, 1.0]), np.array([0.4, 0.6])]
    rows = ranked_pairs(
        np.array([0, 2, 1]), matrix, np.array([0.0, 2.0, 1.0]), ["a", "b", "c"], hist
    )
    assert [(r["from_state_id"], r["to_state_id"]) for r in rows] == [
        ("a", "c"),
        ("c", "b"),
    ]
    assert rows[0]["forward_Oij"] == 0.2 and rows[0]["reverse_Oji"] == 0.6
    assert rows[1]["raw3CV_histogram_intersection"] == 0.6


def test_fixed_grid_retains_overflow_denominator() -> None:
    """Out-of-grid mass remains visible rather than silently renormalized."""
    q = np.array([[0.5, 0.5, 0.5], [2.0, 2.0, 2.0], [0.5, 0.5, 0.5]])
    hist, overflow = raw_histograms(q, np.array([2, 1]), [np.array([0.0, 1.0])] * 3)
    np.testing.assert_allclose(overflow, [0.5, 0.0])
    assert hist[0].sum() == 0.5
    with pytest.raises(ValueError):
        raw_histograms(q, np.array([1]), [np.array([0.0, 1.0])] * 3)


def test_half_selection_keeps_chronology_per_history() -> None:
    """Early and late are chronological within each source, never progress sorted."""
    counts = np.array([4, 2])
    np.testing.assert_array_equal(half_indices(counts, False), [0, 1, 4])
    np.testing.assert_array_equal(half_indices(counts, True), [2, 3, 5])
    with pytest.raises(ValueError):
        half_indices(np.array([3]), False)


def test_grid_extension_preserves_cell_width_origin_and_mass() -> None:
    """Extend bounds alone and recover all observations without edge replacement."""
    from ordered_data import extend_grid

    grid = [np.array([0.0, 0.5, 1.0])] * 3
    q = np.array([[-0.6, 0.2, 0.8], [1.7, 0.7, 0.5]])
    extended = extend_grid(grid, q)
    for edges in extended:
        np.testing.assert_allclose(np.diff(edges), 0.5)
        assert all(x in edges for x in grid[0])
        np.testing.assert_allclose(edges / 0.5, np.rint(edges / 0.5))
    _, outside = raw_histograms(q, np.array([1, 1]), extended)
    np.testing.assert_allclose(outside, 0.0)
    same = extend_grid(grid, np.array([[0.2, 0.3, 0.4]]))
    for before, after in zip(grid, same, strict=True):
        np.testing.assert_array_equal(before, after)
    with pytest.raises(ValueError, match="nonuniform"):
        extend_grid([np.array([0.0, 0.5, 1.1])] * 3, q)
