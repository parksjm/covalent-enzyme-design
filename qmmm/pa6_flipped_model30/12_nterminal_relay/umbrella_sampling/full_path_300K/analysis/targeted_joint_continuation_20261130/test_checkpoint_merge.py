"""Protect canonical-prefix identity and once-only production discard semantics."""

import numpy as np
import pytest
from checkpoint_merge import merge_chunks


def fixture() -> tuple:
    """Return two separate original histories with already retained samples."""
    states = [
        dict(state_id=k, bias={"center": 0}, retained_frames=2) for k in ["a", "b"]
    ]
    return np.arange(12.0).reshape(4, 3), states, np.array([2, 2])


def test_append_replaces_existing_prefix_without_discard() -> None:
    """Continuations retain every appended frame within the original history."""
    q, states, counts = fixture()
    values = np.array([[20.0, 21.0, 22.0]])
    result = merge_chunks(
        q,
        states,
        counts,
        [
            dict(
                state_id="a",
                bias={"center": 0},
                new_history=False,
                q=values,
                production_horizon_ps=30,
            )
        ],
    )
    assert result["counts"].tolist() == [3, 2]
    np.testing.assert_array_equal(result["q"][:3], np.concatenate([q[:2], values]))
    np.testing.assert_array_equal(result["q"][3:], q[2:])
    assert states[0]["retained_frames"] == 2


def test_new_history_adds_separate_state() -> None:
    """New eligible histories stay separate from their seed parent's observations."""
    result = merge_chunks(
        *fixture(),
        [
            dict(
                state_id="c",
                bias={"center": 1},
                new_history=True,
                q=np.ones((3, 3)),
                production_horizon_ps=10,
            )
        ],
    )
    assert result["counts"].tolist() == [2, 2, 3]
    assert result["states"][-1]["discard_once_ps"] == 5


@pytest.mark.parametrize(
    "identity,new_history,bias", [("a", False, 1), ("a", True, 0), ("c", False, 0)]
)
def test_reject_changed_protocol(identity: str, new_history: bool, bias: int) -> None:
    """A changed bias or unknown continuation cannot silently alter the pool."""
    with pytest.raises(ValueError):
        merge_chunks(
            *fixture(),
            [
                dict(
                    state_id=identity,
                    bias={"center": bias},
                    new_history=new_history,
                    q=np.ones((1, 3)),
                    production_horizon_ps=30,
                )
            ],
        )


def test_duplicate_and_nonfinite_updates_fail() -> None:
    """Duplicated histories and invalid observations fail explicitly."""
    update = dict(
        state_id="a",
        bias={"center": 0},
        new_history=False,
        q=np.ones((1, 3)),
        production_horizon_ps=30,
    )
    with pytest.raises(ValueError, match="Duplicate"):
        merge_chunks(*fixture(), [update, update])
    update["q"] = np.array([[np.nan, 0, 0]])
    with pytest.raises(ValueError, match="finite"):
        merge_chunks(*fixture(), [update])
