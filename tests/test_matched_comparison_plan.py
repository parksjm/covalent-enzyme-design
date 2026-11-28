"""Explicit cohort and seed assignment validation without scientific execution."""

from copy import deepcopy

import pytest

from nyl12_covalent.matched_comparison_plan import (
    comparison_matrix,
    matched_seeds,
    worker_queues,
)


def new_plan() -> dict:
    """Return an explicit new matched comparison fixture."""
    names = ["WT", "relay_prot101_05", "relay_prot101_07"]
    return {
        "candidates": [
            {"candidate": name, "gpu_uuid": f"gpu{index // 2}"}
            for index, name in enumerate(names)
        ],
        "seeds": [20261128, 20261129],
        "matched_comparison": {
            "candidate_names": names,
            "previous_seeds": [20261126, 20261127],
        },
    }


def test_complete_balanced_matrix() -> None:
    """Every declared candidate receives every fresh seed once across two GPUs."""
    plan = new_plan()
    before = deepcopy(plan)
    names, seeds, gpus = comparison_matrix(plan)
    queues = worker_queues(names, seeds)
    assert {case for queue in queues for case in queue} == {
        (name, seed) for name in names for seed in seeds
    }
    assert [len(queue) for queue in queues] == [3, 3]
    assert gpus == ("gpu0", "gpu1")
    assert plan == before


def test_legacy_explicit_plan_unchanged() -> None:
    """Existing explicit 03/06 plans remain valid without new metadata."""
    plan = new_plan()
    del plan["matched_comparison"]
    plan["seeds"] = [20261126, 20261127]
    for item, name in zip(
        plan["candidates"], ["WT", "relay_prot101_06", "relay_prot101_03"], strict=True
    ):
        item["candidate"] = name
    before = deepcopy(plan)
    comparison_matrix(plan)
    assert plan == before


@pytest.mark.parametrize("seeds", [[1, 1], [0, 2], [-1, 2], [True, 2], [1], [1.0, 2]])
def test_invalid_seed_pair(seeds: list) -> None:
    """Repeated, noninteger and nonpositive seeds fail explicitly."""
    with pytest.raises(ValueError, match="two distinct positive integer"):
        matched_seeds({"seeds": seeds})


@pytest.mark.parametrize(
    "change",
    [
        "duplicate",
        "nonparent",
        "missing_wt",
        "gpu",
        "wt_gpu",
        "names",
        "no_metadata",
        "reused",
        "inventory",
    ],
)
def test_invalid_comparison(change: str) -> None:
    """Invalid cohort, allocation and freshness metadata cannot launch cases."""
    plan = new_plan()
    if change == "duplicate":
        plan["candidates"][2]["candidate"] = "relay_prot101_05"
    elif change == "nonparent":
        plan["candidates"][2]["candidate"] = "replacement"
    elif change == "missing_wt":
        plan["candidates"][0]["candidate"] = "relay_prot101_03"
    elif change == "gpu":
        plan["candidates"][2]["gpu_uuid"] = "gpu0"
    elif change == "wt_gpu":
        plan["candidates"][0]["gpu_uuid"] = "gpu2"
    elif change == "names":
        plan["matched_comparison"]["candidate_names"] = []
    elif change == "no_metadata":
        del plan["matched_comparison"]
    elif change == "reused":
        plan["seeds"] = [20261126, 20261128]
    else:
        plan["matched_comparison"]["previous_seeds"] = []
    with pytest.raises(ValueError):
        comparison_matrix(plan)
