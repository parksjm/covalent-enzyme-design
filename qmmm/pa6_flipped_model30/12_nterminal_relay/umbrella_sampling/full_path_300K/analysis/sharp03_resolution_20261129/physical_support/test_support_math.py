"""Tests for weighting, missing support, connectivity and persistent exchanges."""

from __future__ import annotations

import numpy as np
import pytest

from support_math import (
    committed_transitions,
    connection,
    effective,
    grid,
    profile,
    support,
    transitions,
)


@pytest.fixture
def sample() -> tuple[dict, list[dict]]:
    """Provide a physically explicit donor-to-acceptor history."""
    owner = np.r_[np.full(6, 13916), np.full(6, 13905)]
    q = np.tile([-1.5, -0.9, -2.0], (12, 1))
    q[6:, 1] = 0.9
    data = {
        "q": q,
        "weights": np.full(12, 1 / 12),
        "history": np.zeros(12, dtype=int),
        "time_ps": np.arange(12) * 0.05,
        "s": np.linspace(0.25, 0.31, 12),
        "hg1_owner": owner,
        "r_og1_hg1": np.where(owner == 13916, 1.0, 1.9),
        "r_nalpha_hg1": np.where(owner == 13905, 1.0, 1.9),
        "r_nleave_hg1": np.full(12, 3.0),
        "r_c_n": np.full(12, 1.35),
    }
    return data, [{"state_id": "test", "group": "group"}]


def test_effective_and_support(sample: tuple) -> None:
    data, states = sample
    result = support(np.ones(12, dtype=bool), data, states)
    assert result["mass"] == 1
    assert result["weight_ess"] == pytest.approx(12)
    assert result["history_weight_ess"] == 1
    assert result["owner_fractions"]["13905"] == pytest.approx(0.5)
    assert effective(np.array([])) == 0
    assert (
        support(np.zeros(12, dtype=bool), data, states)["maximum_frame_fraction"]
        is None
    )


def test_profile_missing_bins_and_unchanged_mass(sample: tuple) -> None:
    data, _ = sample
    result = profile(data, np.ones(12, dtype=bool), np.array([0.2, 0.24, 0.28, 0.32]))
    assert result["Nalpha_fraction"][0] is None
    assert result["Nalpha_fraction"][1:] == pytest.approx([0, 1])
    assert sum(result["mass"]) == pytest.approx(1)
    assert result["counts"] == [0, 6, 6]


def test_histogram_mass_ess() -> None:
    result = grid(
        np.array([0.0, 0.0, 1.0]),
        np.zeros(3),
        np.array([0.1, 0.2, 0.7]),
        (np.array([-0.5, 0.5, 1.5]), np.array([-0.5, 0.5])),
    )
    assert result["counts"].sum() == 3
    assert result["mass"].sum() == 1
    assert result["ess"][0, 0] == pytest.approx(1.8)


def test_connectivity_detects_physical_hole() -> None:
    counts = np.full((2, 4), 10.0)
    edges = np.array([-1.0, -0.5, 0.0, 0.5, 1.0])
    assert connection(counts, counts, edges)[0]["connected_donor_acceptor"]
    counts[:, 2] = 0
    assert not connection(counts, counts, edges)[0]["connected_donor_acceptor"]


def test_committed_exchange_and_owner_count(sample: tuple) -> None:
    data, states = sample
    assert transitions(data, states)["histories"][0]["owner_flips"] == 1
    result = committed_transitions(data, states, 1.25, 0.2)
    assert result["count"] == 1
    assert result["events"][0]["from"] == "OH"
    assert result["events"][0]["to"] == "NH"


def test_flickering_is_not_committed(sample: tuple) -> None:
    data, states = sample
    data["r_og1_hg1"] = np.tile([1.0, 1.9], 6)
    data["r_nalpha_hg1"] = np.tile([1.9, 1.0], 6)
    assert committed_transitions(data, states, 1.25, 0.1)["count"] == 0


def test_distant_shared_and_time_gaps_do_not_count(sample: tuple) -> None:
    data, states = sample
    data["r_og1_hg1"][:] = 2
    data["r_nalpha_hg1"][:] = 2
    assert committed_transitions(data, states, 1.25, 0.1)["count"] == 0
    data, states = sample
    data["r_og1_hg1"] = np.r_[np.ones(6), np.full(6, 1.9)]
    data["r_nalpha_hg1"] = np.r_[np.full(6, 1.9), np.ones(6)]
    data["time_ps"][6:] += 1
    assert committed_transitions(data, states, 1.25, 0.1)["count"] == 0


def test_tiny_weight_bins_remain_accurate(sample: tuple) -> None:
    """Catch numpy.histogram cumulative subtraction across extreme weights."""
    data, _ = sample
    data["weights"] = np.r_[np.ones(6), np.full(6, 1e-30)]
    result = profile(data, np.ones(12, dtype=bool), np.array([0.2, 0.28, 0.32]))
    assert result["mass"][1] == pytest.approx(6e-30, rel=1e-12, abs=0)
    assert result["weight_ess"][1] == pytest.approx(6)
    assert result["Nalpha_fraction"][1] == pytest.approx(1)
