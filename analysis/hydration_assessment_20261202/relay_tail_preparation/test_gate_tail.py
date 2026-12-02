"""Verify the canary gate prevents unqualified native production."""

import json
from pathlib import Path
import subprocess

import pytest

import gate_tail


@pytest.mark.parametrize(
    "passed,parity", [(False, True), (True, False), (False, False)]
)
def test_rejected_canary_never_starts_production(
    tmp_path: Path, monkeypatch: pytest.MonkeyPatch, passed: bool, parity: bool
) -> None:
    """Each independent failed acceptance field stops the native release."""
    (tmp_path / "canary_acceptance.json").write_text(
        json.dumps({"passed": passed, "actual_stage_to_cache_parity_passed": parity})
    )
    calls = []
    monkeypatch.setattr(gate_tail, "BASE", tmp_path)
    monkeypatch.setattr(gate_tail.subprocess, "run", lambda *a, **k: calls.append(a))
    with pytest.raises(ValueError, match="qualification failed"):
        gate_tail.main()
    assert len(calls) == 1


def test_accepted_canary_starts_exact_worker(
    tmp_path: Path, monkeypatch: pytest.MonkeyPatch
) -> None:
    """Only accepted native/cache qualification reaches the bounded worker."""
    (tmp_path / "canary_acceptance.json").write_text(
        json.dumps({"passed": True, "actual_stage_to_cache_parity_passed": True})
    )
    calls = []
    monkeypatch.setattr(gate_tail, "BASE", tmp_path)
    monkeypatch.setattr(
        gate_tail.subprocess, "run", lambda *a, **k: calls.append((a, k))
    )
    gate_tail.main()
    assert len(calls) == 2
    assert calls[1][0][0][-1] == str(tmp_path / "run_native.py")
    assert all(k["check"] is True for _, k in calls)


def test_native_failure_stops_gate(monkeypatch: pytest.MonkeyPatch) -> None:
    """A failed native canary process propagates before any receipt is read."""

    def fail(*args: object, **kwargs: object) -> None:
        raise subprocess.CalledProcessError(1, "native canary")

    monkeypatch.setattr(gate_tail.subprocess, "run", fail)
    with pytest.raises(subprocess.CalledProcessError):
        gate_tail.main()
