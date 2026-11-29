"""Validate isolated native chart preparation and bounded execution contracts."""

from __future__ import annotations

import json
from pathlib import Path

import numpy as np
import pytest

import direct_prepare as prepare
import direct_runtime as runtime
import native_bias_probe as probe
import test_relay_targeted as fixtures
from test_relay_targeted import plan as plan
from nyl12_covalent.neb_umbrella_campaign import digest
from nyl12_covalent.relay_targeted import verify_target
from nyl12_covalent.relay_umbrella_cv import RelayBiasWindow, cross_bias_energies


def paired_plan(path: Path, ramp: bool = False) -> Path:
    """Extend an immutable parent fixture with both independently named starts."""
    data = json.loads(path.read_text())
    target = data["targets"][0]
    target.pop("k")
    target["force_constants"] = [25.0, 100.0]
    data["output"] = str(path.parent / "direct_controls")
    data["targets"] = [
        dict(
            target,
            label=family,
            centers_A=[-0.5, -1.9],
            source_features_A=[-0.5, -1.0 if ramp else -1.9],
            source_lineage={"lineage_family": family},
            initial_ig=1000 + index * 100,
        )
        for index, family in enumerate(["original", "late"])
    ]
    path.write_text(json.dumps(data))
    return path


def test_immutable_schedule_native_bias_and_budget(plan: Path) -> None:
    """Five excluded checkpoints precede three matched native production blocks."""
    result = prepare.prepare_reviewed_targets(
        paired_plan(plan), "direct_controls", prepare.validate_direct_targets
    )
    cfg = verify_target(result, digest(result))
    assert cfg["production_horizon_ps"] == 15
    assert cfg["production_discard_once_ps"] == 5
    assert cfg["physical_hamiltonian_sha256"] == "parent Hamiltonian"
    row = cfg["windows"][0]
    assert row["bias"]["force_constants"] == [25.0, 100.0]
    assert [spec["steps"] for spec in row["stages"]] == [2000] * 5 + [10000] * 3
    assert [spec["pmf_included"] for spec in row["stages"]] == [False] * 5 + [True] * 3
    for spec in row["stages"]:
        rst = (result.parent / spec["input"]).with_name("umbrella.RST").read_text()
        assert rst.count("&rst") == 2 and "rk2=25" in rst and "rk2=100" in rst
        assert "13905,13917,19929,13917" in rst
        assert "13916,13917,13905,13917" not in rst
    with pytest.raises(FileExistsError):
        prepare.prepare_reviewed_targets(
            plan, "direct_controls", prepare.validate_direct_targets
        )


def test_ramp_is_explicit_excluded_and_bounded(plan: Path) -> None:
    """Large coordinate shifts use retained at-most0.3A center increments."""
    data = json.loads(paired_plan(plan, ramp=True).read_text())
    schedule = prepare.stage_schedule(data["targets"][0])
    centers = [data["targets"][0]["source_features_A"]] + [
        spec["centers_A"] for spec in schedule
    ]
    assert np.max(abs(np.diff(np.asarray(centers), axis=0))) <= 0.3 + 1e-12
    assert schedule[0]["role"] == "approach_ramp_excluded"
    assert sum(spec["role"] == "production" for spec in schedule) == 3


@pytest.mark.parametrize(
    "problem", ["missing_family", "duplicate", "chart", "force", "family", "features"]
)
def test_reject_invalid_scientific_plan(plan: Path, problem: str) -> None:
    """Chart, spring and seed family errors fail before output is created."""
    rows = json.loads(paired_plan(plan).read_text())["targets"]
    if problem == "missing_family":
        rows.pop()
    elif problem == "duplicate":
        rows.append(rows[0])
    elif problem == "chart":
        rows[0]["feature_names"] = ["q_acyl", "q_act"]
    elif problem == "force":
        rows[0]["force_constants"] = [25.0, 25.0]
    elif problem == "family":
        rows[0]["source_lineage"]["lineage_family"] = "mixed"
    else:
        rows[0]["source_features_A"] = [1]
    with pytest.raises(ValueError):
        prepare.validate_direct_targets(rows)


def test_runtime_runs_exact_budget_and_stage_specific_diagnostics(
    plan: Path, monkeypatch: pytest.MonkeyPatch
) -> None:
    """Qualified engine/checkpoint/diagnostic helpers handle each explicit stage."""
    result = prepare.prepare_reviewed_targets(
        paired_plan(plan, ramp=True), "direct_controls", prepare.validate_direct_targets
    )
    monkeypatch.setattr(fixtures, "runtime", runtime)
    checks, diagnostics = fixtures._fake_runtime(monkeypatch)
    runtime.run_reviewed_target(result, "original", digest(result), 2)
    cfg = json.loads(result.read_text())
    status = json.loads((result.parent / "original/window_status.json").read_text())
    assert status["status"] == "completed" and status["production_ps"] == 15
    stages = cfg["windows"][0]["stages"]
    assert checks.call_count == diagnostics.call_count == len(stages)
    assert diagnostics.call_args_list[0].args[1]["bias"] == stages[0]["bias"]
    assert diagnostics.call_args_list[-1].args[1]["bias"] == cfg["windows"][0]["bias"]
    with pytest.raises(FileExistsError):
        runtime.run_reviewed_target(result, "original", digest(result), 2)


def test_runtime_retains_failure(plan: Path, monkeypatch: pytest.MonkeyPatch) -> None:
    """Failed native acceptance is a retained terminal scientific outcome."""
    result = prepare.prepare_reviewed_targets(
        paired_plan(plan), "direct_controls", prepare.validate_direct_targets
    )
    monkeypatch.setattr(fixtures, "runtime", runtime)
    fixtures._fake_runtime(monkeypatch)
    monkeypatch.setattr(runtime, "ensure_diagnostics", lambda *args: False)
    with pytest.raises(ValueError, match="parity"):
        runtime.run_reviewed_target(result, "original", digest(result), 2)
    status = json.loads((result.parent / "original/window_status.json").read_text())
    assert status["status"] == "failed"


def test_two_chart_cross_bias_and_gradient() -> None:
    """Both physical charts share a correctly differentiated no-half bias matrix."""
    rng = np.random.default_rng(83)
    xyz = rng.normal(size=(19929, 3))
    direct = RelayBiasWindow(("q_acyl", "q_del"), (-0.5, -1.9), (25.0, 100.0))
    activation = RelayBiasWindow(("q_acyl", "q_act"), (-0.5, 0.9), (25.0, 25.0))
    raw = probe.raw_features(xyz)
    table = cross_bias_energies(
        {name: [value] for name, value in raw.items()}, [direct, activation]
    )
    for index, bias in enumerate([direct, activation]):
        assert table[index, 0] == pytest.approx(
            sum(
                force * (raw[name] - center) ** 2
                for name, center, force in zip(
                    bias.feature_names,
                    bias.centers_A,
                    bias.force_constants,
                    strict=True,
                )
            )
        )
    grad = probe.cartesian_gradient(xyz, direct)
    for atom in [13904, 13915, 13916, 19915, 19928]:
        for axis in range(3):
            values = []
            for shift in [1e-5, -1e-5]:
                point = xyz.copy()
                point[atom, axis] += shift
                q = probe.raw_features(point)
                values.append(
                    cross_bias_energies({k: [v] for k, v in q.items()}, [direct])[0, 0]
                )
            assert (values[0] - values[1]) / 2e-5 == pytest.approx(
                grad[atom, axis], abs=1e-6
            )


def test_zero_step_input_fails_on_missing_control() -> None:
    """Zero-step preparation preserves native physics and fails missing controls."""
    source = "nstlim=10000, ntpr=100, ntwx=100, ntwr=500, ioutfm=1, qmcharge=-2"
    result = probe.render_input(source)
    assert "nstlim=0" in result and "ntwf=1" in result and "qmcharge=-2" in result
    with pytest.raises(ValueError):
        probe.render_input("nstlim=1")
