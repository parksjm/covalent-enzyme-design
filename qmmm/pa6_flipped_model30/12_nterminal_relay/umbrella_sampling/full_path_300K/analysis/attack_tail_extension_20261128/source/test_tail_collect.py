"""Regression checks for dynamic manifests and independent history pooling."""

import json
from pathlib import Path
import numpy as np
import pytest
import tail_collect as t


def group(name: str = "a", source: str = "one", count: int = 200) -> dict:
    return dict(
        states=[dict(state_id=name, bias={"center": 1})],
        proofs=[dict(source_sha256={"a.csv": source})],
        q=np.zeros((count, 3)),
        counts=np.array([count]),
    )


def test_combine() -> None:
    result = t.combine([group(), group("b", "two")], 2)
    assert result["independent_histories"] == 2
    assert result["unique_bias_potentials"] == 1
    assert result["bootstrap_eligible"]
    assert result["q"].shape == (400, 3)


@pytest.mark.parametrize(
    "other,expected", [(group(), 2), (group("b"), 2), (group("b", "two"), 3)]
)
def test_reject_duplicates(other: dict, expected: int) -> None:
    with pytest.raises(ValueError):
        t.combine([group(), other], expected)


@pytest.mark.parametrize(
    "counts,result",
    [([], False), ([100], False), ([200], True), ([250], False), ([300, 200], True)],
)
def test_gate(counts: list[int], result: bool) -> None:
    assert t.actual_gate(np.array(counts)) is result


def test_manifest(tmp_path: Path, monkeypatch: pytest.MonkeyPatch) -> None:
    path = tmp_path / "prepared.json"
    path.write_text(json.dumps(dict(windows=[dict(label="a")])))
    config = dict(tail_prepared=str(path), tail_prepared_sha256=t.digest(path))
    monkeypatch.setattr(t, "registration", lambda: config)
    assert len(t.manifest("tail_prepared")[1]["windows"]) == 1
    monkeypatch.setattr(t, "accepted_horizon", lambda *a: 15)
    assert t.common_horizon("tail_prepared") == 15
    config["tail_prepared_sha256"] = "bad"
    with pytest.raises(ValueError):
        t.manifest("tail_prepared")


def test_ready(monkeypatch: pytest.MonkeyPatch) -> None:
    monkeypatch.setattr(
        t,
        "registration",
        lambda: {"new_cohorts": [{"key": "tail_prepared", "group": "attack_tail"}]},
    )
    monkeypatch.setattr(
        t, "common_horizon", lambda key: 15 if key == "tail_prepared" else 30
    )
    assert t.ready(15)
    assert not t.ready(20)
    with pytest.raises(ValueError):
        t.ready(11)


def test_collect_tail(tmp_path: Path, monkeypatch: pytest.MonkeyPatch) -> None:
    monkeypatch.setattr(
        t,
        "registration",
        lambda: {"new_cohorts": [{"key": "tail_prepared", "group": "attack_tail"}]},
    )
    baseline = group()
    baseline["states"] = [
        dict(state_id=f"main/{i}", bias={"center": i}) for i in range(100)
    ]
    baseline["config"] = {}
    baseline["counts"] = np.full(100, 200)
    baseline["q"] = np.zeros((20000, 3))
    selected = dict(main_horizon_ps=95, supplemental_lineages=[dict(eligible=True)])
    monkeypatch.setattr(t, "ready", lambda h: True)
    monkeypatch.setattr(t, "inventory", lambda: selected)
    monkeypatch.setattr(t, "collect", lambda *a: baseline)
    monkeypatch.setattr(t, "common_horizon", lambda k: 25)
    monkeypatch.setattr(
        t, "manifest", lambda k: (tmp_path / k, dict(windows=[dict(label=k)]))
    )
    monkeypatch.setattr(t, "load_cohort", lambda p, h, c, g, n: group(g, g))
    result = t.collect_tail(15, tmp_path)
    assert result["independent_histories"] == 102
    assert result["actual_main_horizon_ps"] == 95
    assert result["cohort_horizons_ps"] == dict(boundary_prepared=25, tail_prepared=15)
    monkeypatch.setattr(t, "load_cohort", lambda *a: None)
    with pytest.raises(ValueError):
        t.collect_tail(15, tmp_path)
    selected["supplemental_lineages"][0]["eligible"] = False
    with pytest.raises(ValueError):
        t.collect_tail(15, tmp_path)
    monkeypatch.setattr(t, "ready", lambda h: False)
    with pytest.raises(ValueError):
        t.collect_tail(15, tmp_path)


def test_all_new_cohorts_required(monkeypatch: pytest.MonkeyPatch) -> None:
    monkeypatch.setattr(
        t,
        "registration",
        lambda: {"new_cohorts": [{"key": "tail"}, {"key": "delivery"}]},
    )
    monkeypatch.setattr(
        t, "common_horizon", lambda key: 10 if key == "delivery" else 30
    )
    assert t.ready(10)
    assert not t.ready(15)
