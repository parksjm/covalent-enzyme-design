"""Test failure/deadline/checkpoint contracts offline against the frozen runner."""

import importlib.util
import json
from pathlib import Path
import queue
import threading
import time

import pytest

BASE = Path(__file__).resolve().parent / "attempt01"


@pytest.fixture
def runner(tmp_path: Path, monkeypatch: pytest.MonkeyPatch) -> object:
    """Load unchanged release source while redirecting every mutation to pytest tmp."""
    monkeypatch.syspath_prepend(str(BASE / "source"))
    monkeypatch.syspath_prepend(str(BASE))
    spec = importlib.util.spec_from_file_location(
        "offline_pilot_runner", BASE / "run_pilot.py"
    )
    module = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(module)
    engine = tmp_path / "engine"
    engine.write_text("qualified engine")
    source = tmp_path / "source.txt"
    source.write_text("pinned source")
    (tmp_path / "manifest.json").write_text(
        json.dumps({"source.txt": module.digest(source)})
    )
    cfg = {
        "engine_sha256": module.digest(engine),
        "parameter_sha256": {},
        "deadline_utc": "2100-01-01T00:00:00+00:00",
        "windows": [],
    }
    monkeypatch.setattr(module, "BASE", tmp_path)
    monkeypatch.setattr(module, "ENGINE", engine)
    monkeypatch.setattr(module, "CFG", cfg)
    monkeypatch.setattr(module, "START", time.monotonic())

    class OfflineQueue(queue.Queue):
        def get(self, block: bool = True, timeout: float | None = None) -> object:
            """Keep the tested orchestration wait bounded in an offline fixture."""
            return super().get(block=block, timeout=0.05)

    monkeypatch.setattr(module, "EVENTS", OfflineQueue())
    monkeypatch.setattr(module, "journal", lambda *args: None)
    return module


@pytest.mark.parametrize(
    "condition", ["engine", "source", "parameter", "deadline", "elapsed"]
)
def test_changed_prerequisites_fail(runner: object, condition: str) -> None:
    """Reject stale runtime/source/parameters and both finite-budget boundaries."""
    if condition == "engine":
        runner.ENGINE.write_text("changed engine")
    elif condition == "source":
        (runner.BASE / "source.txt").write_text("changed source")
    elif condition == "parameter":
        path = runner.BASE / "parameter"
        path.write_text("old parameter")
        runner.CFG["parameter_sha256"][str(path)] = runner.digest(path)
        path.write_text("new parameter")
    elif condition == "deadline":
        runner.CFG["deadline_utc"] = "2000-01-01T00:00:00+00:00"
    else:
        runner.START -= 48 * 3600 + 1
    with pytest.raises((ValueError, TimeoutError)):
        runner.verify()


def production_gate(runner: object) -> None:
    """Write a synthetic source-bound gate solely in pytest's temporary directory."""
    cache = runner.BASE / "cache"
    cache.write_text("accepted actual cache placeholder")
    gate = {
        "accepted": True,
        "manifest_sha256": runner.digest(runner.BASE / "manifest.json"),
        "cache_sha256": {"cache": runner.digest(cache)},
    }
    (runner.BASE / "native_export_cache_gate.json").write_text(json.dumps(gate))


def test_corrupt_canary_cannot_release_workers(runner: object) -> None:
    """A changed cache rejects production before any worker is submitted."""
    production_gate(runner)
    (runner.BASE / "cache").write_text("corrupted")
    with pytest.raises(ValueError, match="Canary cache changed"):
        runner.main("production")


def test_all_four_histories_publish_each_exact_checkpoint(
    runner: object,
    monkeypatch: pytest.MonkeyPatch,
) -> None:
    """Exercise real bounded orchestration with fake stages and isolated outputs."""
    production_gate(runner)
    lock = threading.Lock()
    calls = []
    active = 0
    maximum = 0
    for index in range(4):
        label = f"history{index}"
        (runner.BASE / label).mkdir()
        stages = [
            {"label": name}
            for name in (
                "00_canary",
                "01_equilibration",
                "02_production_5ps",
                "03_production_10ps",
                "04_production_15ps",
            )
        ]
        runner.CFG["windows"].append({"label": label, "stages": stages})

    def stage(row: dict, spec: dict, start: Path) -> dict:
        nonlocal active, maximum
        with lock:
            active += 1
            maximum = max(maximum, active)
            calls.append((row["label"], spec["label"], start.parent.name))
        time.sleep(0.005)
        with lock:
            active -= 1
        return {"frames": 100}

    monkeypatch.setattr(runner, "stage_run", stage)
    runner.main("production")
    assert len(calls) == 16 and maximum <= 4
    for index in range(4):
        state = json.loads((runner.BASE / f"history{index}/state.json").read_text())
        assert state["production_ps"] == 15
        assert state["discard_once_ps"] == 5 and state["retained_ps"] == 10
        assert state["accepted_for_pooling"] is False
    checkpoints = list(runner.BASE.glob("checkpoint_*.json"))
    assert len(checkpoints) == 4
    assert all(len(json.loads(p.read_text())["histories"]) == 4 for p in checkpoints)
    runner.verify()
