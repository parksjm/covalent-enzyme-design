"""Guard exact history identity, no zero-count rows, and trim chronology."""

import numpy as np
import pytest

from selection import CASES, select_frames


def test_drop_cases_keep_all_other_histories() -> None:
    """Drop only the two named histories and retain every unrelated frame."""
    labels = ["unrelated", *CASES["drop_original_starts"], *CASES["drop_late_starts"]]
    counts = np.array([2, 3, 4, 5, 6])
    for case, removed in [
        ("drop_original_starts", [1, 2]),
        ("drop_late_starts", [3, 4]),
    ]:
        ids, rows, kept = select_frames(labels, counts, case)
        assert rows.tolist() == [i for i in range(5) if i not in removed]
        assert kept.tolist() == counts[rows].tolist()
        offsets = np.r_[0, np.cumsum(counts)]
        expected = np.concatenate([np.arange(offsets[i], offsets[i + 1]) for i in rows])
        assert np.array_equal(ids, expected)
        assert np.all(kept > 0)


def test_trim_is_both_main_only_preserving_every_later_frame() -> None:
    """Trim equal initial spans in both main histories, not supplemental IDs."""
    labels = ["unrelated", *CASES["trim_main_first35ps"], "geranium_mixing6/A026_late"]
    counts = np.array([2, 8, 9, 3])
    ids, rows, kept = select_frames(
        labels, counts, "trim_main_first35ps", trim_frames=3
    )
    assert rows.tolist() == [0, 1, 2, 3]
    assert kept.tolist() == [2, 5, 6, 3]
    assert ids.tolist() == [0, 1, *range(5, 10), *range(13, 22)]


@pytest.mark.parametrize(
    "kind",
    [
        "duplicate",
        "misaligned",
        "zero",
        "fractional",
        "missing",
        "case",
        "trimzero",
        "trimall",
    ],
)
def test_invalid_selections_fail_explicitly(kind: str) -> None:
    """Reject ambiguous labels, invalid counts and empty retained states."""
    labels = list(CASES["trim_main_first35ps"])
    counts = np.array([4, 5])
    case, trim = "trim_main_first35ps", 1
    if kind == "duplicate":
        labels[1] = labels[0]
    if kind == "misaligned":
        labels.append("extra")
    if kind == "zero":
        counts[0] = 0
    if kind == "fractional":
        counts = np.array([4.5, 5])
    if kind == "missing":
        labels[1] = "some/other_history"
    if kind == "case":
        case = "unknown"
    if kind == "trimzero":
        trim = 0
    if kind == "trimall":
        trim = 4
    with pytest.raises(ValueError):
        select_frames(labels, counts, case, trim)
