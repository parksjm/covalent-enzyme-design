"""Prospective stochastic streams and exact owned-heater adoption safety."""

from __future__ import annotations

import json
from pathlib import Path
import signal
import subprocess
import sys
import time

import numpy as np
import pytest

from nyl12_covalent.deacylation_hydration import digest
import nyl12_covalent.hydration_pair_adoption as adoption
from nyl12_covalent.hydration_pair_seeds import matched_seed_map, stage_seeds


def test_stage_streams_are_unique_reproducible_and_paired() -> None:
    streams = matched_seed_map()
    values = [value for row in streams.values() for value in row.values()]
    assert len(values) == len(set(values)) == 14
    assert all(0 < value <= 2147483647 for value in values)
    assert streams == matched_seed_map()
    for replica in (1, 2):
        retained, removed = stage_seeds(replica), stage_seeds(replica)
        assert retained == removed
        assert len({retained[f"production_{i:02d}"] for i in range(1, 6)}) == 5
    with pytest.raises(ValueError, match="replica"):
        stage_seeds(3)


def test_linux_process_stat_lifetime_and_exit_status(tmp_path: Path) -> None:
    entry = tmp_path / "123"
    entry.mkdir()
    fields = ["0"] * 50
    fields[0], fields[1], fields[19], fields[49] = "Z", "456", "789", "256"
    (entry / "stat").write_text("123 (python) " + " ".join(fields))
    (entry / "cmdline").write_bytes(b"python\0worker.py\0")
    result = adoption.process_state(123, tmp_path)
    assert result == dict(
        pid=123,
        state="Z",
        parent_pid=456,
        start_ticks="789",
        wait_status=256,
        command="python worker.py ",
    )


def test_wait_requires_exact_native_lifetime_and_success(
    monkeypatch: pytest.MonkeyPatch,
) -> None:
    record = dict(native_pid=1, native_start_ticks="native")
    monkeypatch.setattr(adoption, "verify_held_controller", lambda *args: {})
    state = dict(state="Z", start_ticks="native", wait_status=0)
    monkeypatch.setattr(adoption, "process_state", lambda pid: state)
    assert (
        adoption.wait_for_heating(record, Path("source"), time.monotonic() + 10)[
            "exit_code"
        ]
        == 0
    )
    state["wait_status"] = 256
    with pytest.raises(ValueError, match="exit 1"):
        adoption.wait_for_heating(record, Path("source"), time.monotonic() + 10)
    state["start_ticks"] = "reused"
    with pytest.raises(ValueError, match="lifetime"):
        adoption.wait_for_heating(record, Path("source"), time.monotonic() + 10)
    state.update(start_ticks="native", state="T")
    with pytest.raises(ValueError, match="stopped unexpectedly"):
        adoption.wait_for_heating(record, Path("source"), time.monotonic() + 10)
    with pytest.raises(TimeoutError, match="deadline"):
        adoption.wait_for_heating(record, Path("source"), time.monotonic() - 1)


def test_real_unreaped_child_exposes_exit_status_without_reaping() -> None:
    """The host kernel retains exact native exit status while its owner is held."""
    child = subprocess.Popen([sys.executable, "-c", "raise SystemExit(3)"])
    try:
        for _ in range(100):
            observed = adoption.process_state(child.pid)
            if observed["state"] == "Z":
                break
            time.sleep(0.01)
        else:
            raise AssertionError("Owned test child did not exit")
        assert observed["wait_status"] == 3 << 8
    finally:
        child.wait(timeout=5)


def test_controller_verification_rejects_pid_reuse_and_wrong_command(
    monkeypatch: pytest.MonkeyPatch,
) -> None:
    source = Path("/runs/attempt04/retained_seed01")
    record = dict(controller_pid=10, controller_start_ticks="123")
    state = dict(
        start_ticks="123",
        state="T",
        command=f"/runs/attempt04/run_hydration_product_pair.py run {source}",
    )
    monkeypatch.setattr(adoption, "process_state", lambda pid: state)
    assert adoption.verify_held_controller(record, source) == state
    for field, bad in (
        ("start_ticks", "different"),
        ("state", "R"),
        ("command", "unrelated"),
    ):
        before = state[field]
        state[field] = bad
        with pytest.raises(ValueError, match="identity/state"):
            adoption.verify_held_controller(record, source)
        state[field] = before


def test_retirement_signals_only_stopped_owner_after_native_exit(
    tmp_path: Path, monkeypatch: pytest.MonkeyPatch
) -> None:
    source = tmp_path / "attempt04/replica"
    source.mkdir(parents=True)
    (source / "native_state.json").write_text(json.dumps(dict(status="running")))
    record = dict(controller_pid=10, native_pid=11, controller_start_ticks="owner")
    signals = []
    monkeypatch.setattr(adoption, "verify_held_controller", lambda *args: {})
    monkeypatch.setattr(adoption, "journal", lambda *args: None)
    native = dict(state="Z", start_ticks="native", wait_status=0)
    monkeypatch.setattr(adoption, "process_state", lambda pid: native)
    monkeypatch.setattr(
        adoption.os, "pidfd_open", lambda pid, flags: 12345, raising=False
    )
    monkeypatch.setattr(adoption.os, "close", lambda descriptor: None)
    monkeypatch.setattr(
        adoption.signal,
        "pidfd_send_signal",
        lambda descriptor, sig: signals.append((descriptor, sig)),
        raising=False,
    )
    adoption.retire_controller(tmp_path, source, record, native)
    assert signals == [(12345, signal.SIGTERM), (12345, signal.SIGCONT)]
    assert (
        json.loads((source / "native_state.json").read_text())["status"]
        == "retired_to_continuation"
    )
    native["state"] = "R"
    with pytest.raises(ValueError, match="unaccepted/live"):
        adoption.retire_controller(tmp_path, source, record, native)
    assert len(signals) == 2


def test_adoption_requires_native_inputs_and_topology_identity(
    tmp_path: Path, monkeypatch: pytest.MonkeyPatch
) -> None:
    source = tmp_path / "attempt04/replica"
    heat = source / "heat"
    heat.mkdir(parents=True)
    (source.parent / "manifest.json").write_text("{}")
    (heat / "system.prmtop").write_text("qualified topology")
    (heat / "run.mdin").write_text("qualified heating")
    (heat / "restart.ncrst").write_text("qualified native restart")
    (heat / "process.json").write_text(
        json.dumps(dict(input_sha256={"run.mdin": digest(heat / "run.mdin")}))
    )
    state = tmp_path / "state"
    state.mkdir()
    (state / "system.prmtop").write_text("qualified topology")
    branch = tmp_path / "attempt05/replica"
    branch.mkdir(parents=True)
    config = dict(
        adopt_heating=dict(
            source_branch=str(source),
            held_process=dict(native_pid=11),
            source_manifest_sha256=digest(source.parent / "manifest.json"),
        )
    )
    retired = []
    monkeypatch.setattr(adoption, "verify_release", lambda *args: {})
    monkeypatch.setattr(adoption, "journal", lambda *args: None)
    monkeypatch.setattr(adoption, "wait_for_heating", lambda *args: dict(exit_code=0))
    monkeypatch.setattr(
        adoption, "validate_stage", lambda *args: dict(candidate_hold=False)
    )
    monkeypatch.setattr(
        adoption, "retire_controller", lambda *args: retired.append(args)
    )
    result, hold = adoption.adopt_heating(
        branch, state, {}, np.array([True]), object(), config, 1e20
    )
    assert result == branch / "heat/restart.ncrst" and not hold and len(retired) == 1
    assert (branch / "heat/adopted_native_process.json").exists()
    (heat / "run.mdin").write_text("changed")
    with pytest.raises(ValueError, match="input identity"):
        adoption.adopt_heating(
            branch, state, {}, np.array([True]), object(), config, 1e20
        )
