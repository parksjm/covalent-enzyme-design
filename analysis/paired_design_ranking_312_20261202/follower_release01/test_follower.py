"""Fail-closed tests for the isolated finite paired-ranking publisher."""

from __future__ import annotations

import json
from pathlib import Path

import pytest

import follower
from run_cycle import digest, pin_files, validate


def minimal() -> tuple[dict, dict]:
    """Return a qualified synthetic case for focused acceptance tests."""
    case = {
        "candidate": "design",
        "seed": "s",
        "state": "complete",
        "native_physically_accepted": True,
        "force_converged": True,
        "chemical_accepted": True,
        "assembly_accepted": True,
        "contact5_mean": 0.1,
        "protein_iptm": 0.5,
        "sites": [
            {"stage": "Amber_relaxed", "site": s} for s in ("AE", "BF", "CG", "DH")
        ],
    }
    row = {
        "candidate": "design",
        "sequence_sha256": "hash",
        "protection_status": "passed_receipt",
        "complete_seeds": 2,
    }
    return {
        "ranked": [row],
        "rejections": [],
        "target_phi_sign": 1,
        "objectives_maximize": list("abcde"),
        "required_seeds": ["s"],
        "cases": [case],
    }, {"design": "hash"}


def test_validate_accepts() -> None:
    """Require all declared gates without imposing candidate success counts."""
    validate(*minimal())


@pytest.mark.parametrize(
    "gate",
    [
        "force_converged",
        "chemical_accepted",
        "assembly_accepted",
        "native_physically_accepted",
    ],
)
def test_validate_rejects_physics(gate: str) -> None:
    """Every physics failure blocks publication."""
    data, universe = minimal()
    data["cases"][0][gate] = False
    with pytest.raises(ValueError, match="Physics"):
        validate(data, universe)


def test_universe_and_missing_metrics() -> None:
    """Changed sequences and missing native metrics are never silently accepted."""
    data, universe = minimal()
    with pytest.raises(ValueError, match="universe"):
        validate(data, {"other": "hash"})
    data["cases"][0]["contact5_mean"] = None
    with pytest.raises(ValueError, match="confidence"):
        validate(data, universe)


def test_pinning_and_corruption(tmp_path: Path) -> None:
    """Pins recoverable bytes, reuses identical cache and rejects corruption."""
    source = tmp_path / "source.json"
    source.write_text("{}")
    hashes = {str(source): digest(source)}
    cache = tmp_path / "cache"
    first = pin_files(hashes, cache)
    assert pin_files(hashes, cache) == first
    source.write_text("changed")
    with pytest.raises(ValueError, match="Source changed"):
        pin_files(hashes, cache)


def test_signature_and_atomic_publication(
    tmp_path: Path, monkeypatch: pytest.MonkeyPatch
) -> None:
    """Unchanged source identities stay stable and publication replaces atomically."""
    snap = tmp_path / "snapshot"
    snap.mkdir()
    meta = snap / "inspection_authoritative.json"
    meta.write_text(json.dumps({"source_sha256": {"a": "1"}}))
    first = follower.signature(snap)
    assert follower.signature(snap) == first
    meta.write_text(json.dumps({"source_sha256": {"a": "2"}}))
    assert follower.signature(snap) != first
    monkeypatch.setattr(follower, "HERE", tmp_path)
    one = tmp_path / "cycle1"
    one.mkdir()
    two = tmp_path / "cycle2"
    two.mkdir()
    follower.publish_current(one)
    assert (tmp_path / "current").resolve() == one
    follower.publish_current(two)
    assert (tmp_path / "current").resolve() == two
    follower.atomic_json(tmp_path / "state.json", {"process_state": "running"})
    assert (
        json.loads((tmp_path / "state.json").read_text())["process_state"] == "running"
    )


def test_finite_loop_and_unchanged_poll(
    tmp_path: Path, monkeypatch: pytest.MonkeyPatch
) -> None:
    """A finite watcher ranks once across repeated identical source polls."""
    root = tmp_path / "workspace"
    snap = root / "analysis/nyl12_design_inspection312_20261202/current"
    snap.mkdir(parents=True)
    (snap / "inspection_authoritative.json").write_text(
        json.dumps({"source_sha256": {"a": "1"}})
    )
    release = tmp_path / "release"
    release.mkdir()
    monkeypatch.setattr(follower, "HERE", release)
    monkeypatch.setattr(follower, "ROOT", root)
    clock = iter([0.0, 0.0, 0.0, 0.0, 2.0])
    monkeypatch.setattr(follower.time, "time", lambda: next(clock))
    monkeypatch.setattr(follower.time, "sleep", lambda _: None)
    monkeypatch.setattr(follower, "DEADLINE", 1.0)
    calls = []

    def fake_run(snapshot: Path, cycle: Path, cache: Path) -> dict:
        cycle.mkdir(parents=True)
        calls.append(snapshot)
        return {"ranked_pose_recovered": 37}

    monkeypatch.setattr(follower, "run", fake_run)
    monkeypatch.setattr(follower, "journal", lambda *args: None)
    follower.main()
    assert len(calls) == 1
    assert (
        json.loads((release / "state.json").read_text())["process_state"]
        == "deadline_reached"
    )
