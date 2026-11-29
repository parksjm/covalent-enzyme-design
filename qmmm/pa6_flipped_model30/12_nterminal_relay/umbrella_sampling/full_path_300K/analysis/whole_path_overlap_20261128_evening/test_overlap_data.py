"""Scientific-data regression checks against the accepted cached checkpoint."""

import copy
import json
from pathlib import Path

import numpy as np
import pytest

from overlap_data import cache_parity, ordering, short_label

BASE = Path(__file__).resolve().parents[2]
SOURCE = (
    BASE
    / "analysis/support_refresh_20261128_evening/latest106/checkpoint_boundary10ps_latest100"
)


@pytest.fixture
def inputs() -> tuple[dict, dict, dict]:
    """Load immutable accepted point, state sources and original path."""
    return tuple(
        json.loads(p.read_text())
        for p in (
            SOURCE / "point.json",
            SOURCE / "sources.json",
            BASE / "prepared.json",
        )
    )


def test_identity_join_survives_permuted_native_order(inputs: tuple) -> None:
    """Resolve all original adjacent pairs by identity despite reordered storage."""
    _, sources, prepared = inputs
    states = sources["states"][::-1]
    permutation, main = ordering(states, prepared["windows"])
    assert [states[i]["window"] for i in main] == [
        w["label"] for w in prepared["windows"]
    ]
    assert len(set(permutation)) == 106
    assert states[main[30]]["state_id"] == "main57/activation_full_031"
    assert states[main[31]]["state_id"] == "main57/delivery_full_001"
    # A full matrix round-trip preserves every directed entry, including asymmetry.
    native = np.arange(106**2).reshape(106, 106)
    permuted = native[np.ix_(permutation, permutation)]
    inverse = np.argsort(permutation)
    np.testing.assert_array_equal(permuted[np.ix_(inverse, inverse)], native)


@pytest.mark.parametrize(
    "failure", ["duplicate", "missing", "extra_group", "short_path"]
)
def test_reject_invalid_identity_inventories(inputs: tuple, failure: str) -> None:
    """Do not silently duplicate, omit or reorder unrecognized states."""
    _, sources, prepared = copy.deepcopy(inputs)
    states, windows = sources["states"], prepared["windows"]
    if failure == "duplicate":
        states.append(states[-1])
    elif failure == "missing":
        states.pop(0)
    elif failure == "extra_group":
        states[-1]["group"] = "unrecognized"
    else:
        windows.pop()
    with pytest.raises((ValueError, KeyError)):
        ordering(states, windows)


def test_native_bias_cache_reproduces_published_overlap(inputs: tuple) -> None:
    """Reconstruct all directed entries without refitting or renormalizing."""
    point, sources, _ = inputs
    parity = cache_parity(point, sources, np.array(point["overlap"]), SOURCE)
    assert parity["maximum_absolute_overlap_error"] < 1e-12
    assert parity["fit_refitted"] is False
    assert sum(point["counts"]) == 98000
    assert {short_label(s) for s in sources["states"] if s["group"] == "main57"} >= {
        "A001",
        "A031",
        "D001",
        "D026",
    }
    assert all(short_label(s) for s in sources["states"])


def test_native_extent_failure_is_explicit(inputs: tuple) -> None:
    """Reject using a harmonic reconstruction outside the verified native region."""
    point, sources, _ = copy.deepcopy(inputs)
    sources["states"][0]["bias"]["outer_extent_A"] = 1e-10
    with pytest.raises(ValueError, match="Outside native harmonic extent"):
        cache_parity(point, sources, np.array(point["overlap"]), SOURCE)
