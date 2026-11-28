"""Test actual count gates and removal of stale frozen-main metadata."""

from pathlib import Path
import numpy as np
import pytest
import latest_collect as module


@pytest.mark.parametrize(
    ("counts", "expected"),
    [([200, 500, 1500], True), ([100, 500], False), ([250, 500], False)],
)
def test_actual_gate(counts: list[int], expected: bool) -> None:
    """Actual retained chunk counts determine eligibility."""
    assert module.actual_gate(np.array(counts)) is expected


@pytest.mark.parametrize(("horizon", "gate"), [(10, False), (15, True)])
def test_latest_actual_metadata(
    monkeypatch: pytest.MonkeyPatch, horizon: int, gate: bool
) -> None:
    """Latest main horizon survives the legacy combine helper."""
    selected = {"main_horizon_ps": 85}
    old = {"config": {"native": True}}
    new = {"new": True}
    monkeypatch.setattr(module, "inventory", lambda: selected)
    monkeypatch.setattr(module, "collect", lambda config, output: old)
    monkeypatch.setattr(
        module, "registration", lambda: {"boundary_prepared": "/native/prepared.json"}
    )
    monkeypatch.setattr(module, "load_cohort", lambda *args: new)
    monkeypatch.setattr(
        module,
        "combine",
        lambda *args: {
            "counts": np.array([1600] * 100 + [(horizon - 5) * 20] * 6),
            "frozen_baseline_main_horizon_ps": 70,
        },
    )
    result = module.collect_latest(horizon, Path("/unused"))
    assert result["actual_main_horizon_ps"] == 85
    assert result["bootstrap_eligible"] is gate
    assert "frozen_baseline_main_horizon_ps" not in result


def test_missing_new_prefix(monkeypatch: pytest.MonkeyPatch) -> None:
    """A disappearing accepted prefix fails explicitly."""
    monkeypatch.setattr(module, "inventory", lambda: {"main_horizon_ps": 80})
    monkeypatch.setattr(module, "collect", lambda *args: {"config": {}})
    monkeypatch.setattr(
        module, "registration", lambda: {"boundary_prepared": "/native/prepared.json"}
    )
    monkeypatch.setattr(module, "load_cohort", lambda *args: None)
    with pytest.raises(ValueError, match="prefix disappeared"):
        module.collect_latest(10, Path("/unused"))
