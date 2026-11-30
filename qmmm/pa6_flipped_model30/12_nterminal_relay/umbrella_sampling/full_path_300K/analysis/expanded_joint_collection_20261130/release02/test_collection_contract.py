"""Scientific source identity, prefix accounting and eligibility regression tests."""

from __future__ import annotations

from copy import deepcopy
from pathlib import Path
import json
import numpy as np
import pytest

from collection_contract import assemble, validate_final
from block_cache import read_cache
from collect import milestones
from nyl12_covalent.neb_umbrella_campaign import digest

BIAS = dict(
    feature_names=["q_acyl", "q_act", "q_del"],
    centers_A=[0.75, 1.25, 0.35],
    force_constants=[25, 50, 25],
    outer_extent_A=10.0,
)


def block(i: int, *, native_bias: dict | None = None) -> tuple:
    """Build one declared contiguous5ps accepted compact fixture."""
    return (
        np.full((100, 3), float(i)),
        np.arange(1, 101) * 0.05 + 5 * i,
        dict(
            native=dict(
                bias=native_bias or BIAS,
                pmf_included=True,
                source_sha256={f"{i}.csv": str(i)},
            )
        ),
    )


def job(identity: str, new: bool, blocks: list) -> dict:
    """Build one explicit independent native history descriptor."""
    return dict(
        state_id=identity, bias=BIAS, new_history=new, blocks=blocks, lineage={}
    )


def test_exact_prefix_and_once_discard() -> None:
    """Repeated assembly from immutable baseline cannot duplicate old samples."""
    q = np.zeros((200, 3))
    states = [dict(state_id="old", bias=BIAS, retained_frames=200)]
    jobs = [
        job("old", False, [block(3), block(4), block(5)]),
        job("new", True, [block(6), block(7), block(8)]),
    ]
    one = assemble(q, states, np.array([200]), jobs)
    two = assemble(q, states, np.array([200]), jobs)
    assert one["counts"].tolist() == [500, 200]
    np.testing.assert_array_equal(one["q"], two["q"])
    assert one["bootstrap_eligible"]
    assert np.all(one["q"][-200:] == np.repeat([7.0, 8.0], 100)[:, None])
    assert states[0]["retained_frames"] == 200


def test_first_new_block_excluded_second_point_only() -> None:
    """A new lineage becomes point eligible at10ps, CI eligible at15ps."""
    s = [dict(state_id="old", bias=BIAS, retained_frames=200)]
    for n, expected in [(0, [200]), (1, [200]), (2, [200, 100]), (3, [200, 200])]:
        data = assemble(
            np.zeros((200, 3)),
            s,
            np.array([200]),
            [job("new", True, [block(i) for i in range(n)])],
        )
        assert data["counts"].tolist() == expected
        assert data["bootstrap_eligible"] == (n != 2)


@pytest.mark.parametrize("mode", ["gap", "short", "bias", "duplicate", "role"])
def test_invalid_native_chunks_reject(mode: str) -> None:
    """Invalid/duplicate physical samples cannot enter the global fit."""
    blocks = [block(0), block(1)]
    if mode == "gap":
        blocks[1] = (blocks[1][0], blocks[1][1] + 1, blocks[1][2])
    if mode == "short":
        blocks[0] = (blocks[0][0][:-1], blocks[0][1][:-1], blocks[0][2])
    if mode == "bias":
        blocks[0][2]["native"]["bias"] = {}
    if mode == "duplicate":
        blocks[1][2]["native"]["source_sha256"] = {"copy.csv": "0"}
    if mode == "role":
        blocks[0][2]["native"]["pmf_included"] = False
    with pytest.raises(ValueError):
        assemble(
            np.zeros((200, 3)),
            [dict(state_id="old", bias=BIAS, retained_frames=200)],
            np.array([200]),
            [job("new", True, blocks)],
        )


def test_cache_payload_and_clock(tmp_path: Path) -> None:
    """Transfer corruption and discontinuous cached clocks are explicit failures."""
    np.savez_compressed(
        tmp_path / "values.npz", q=np.zeros((100, 3)), time_ps=np.arange(100) * 0.05
    )
    proof = dict(values_sha256=digest(tmp_path / "values.npz"), native=dict(frames=100))
    (tmp_path / "cache.json").write_text(json.dumps(proof))
    assert read_cache(tmp_path)[0].shape == (100, 3)
    (tmp_path / "values.npz").write_bytes(b"bad")
    with pytest.raises(ValueError, match="hash"):
        read_cache(tmp_path)


def final_fixture() -> tuple[dict, dict]:
    """Create count-closed full192 gate input without source coordinates."""
    counts = np.array([1900] * 57 + [500] * 77 + [200] * 58)
    assert counts.sum() == 158400
    states = [
        dict(state_id=str(i), retained_frames=int(n)) for i, n in enumerate(counts)
    ]
    return dict(q=np.zeros((158400, 3)), counts=counts, states=states), dict(
        zip([str(i) for i in range(192)], map(int, counts), strict=True)
    )


def test_final_requires_exact_192_and_two_blocks() -> None:
    """A merely complete-looking or short-lineage final pool cannot receive CI."""
    data, expected = final_fixture()
    validate_final(data, expected)
    for mode in ["identity", "count", "nan", "frames", "short"]:
        bad = deepcopy(data)
        if mode == "identity":
            bad["states"][0]["state_id"] = "different"
        if mode == "count":
            bad["counts"][0] += 100
        if mode == "nan":
            bad["q"][0, 0] = np.nan
        if mode == "frames":
            bad["q"] = bad["q"][:-1]
        if mode == "short":
            bad["counts"][-1] = 100
        with pytest.raises(ValueError):
            validate_final(bad, expected)


def test_milestones_no_cold_failure_or_early_ci() -> None:
    """Explicit native failure does not suppress healthy eligible point checkpoints."""
    jobs = [
        dict(new_history=False, blocks=[1], group="old", process_state="failed")
        for _ in range(12)
    ]
    jobs += [
        dict(new_history=True, blocks=[1, 2], group="repaired_six") for _ in range(6)
    ]
    actual = milestones([dict(jobs=jobs, failed=[dict(label="failed")])])
    assert actual == {"continuation_20ps", "first_new_eligible_point_only"}
    for j in jobs:
        j["blocks"] = [1, 2, 3]
    assert "repaired180_original_subset" in milestones([dict(jobs=jobs)])
    jobs += [
        dict(new_history=True, blocks=[1, 2, 3], group="expanded_twelve")
        for _ in range(12)
    ]
    assert "final192_all_eligible" in milestones([dict(jobs=jobs)])
