"""Verify exhaustive physical bins, exact native owner histories and pair support."""

from pathlib import Path

import numpy as np
import pytest

import recovery_physical as physical


def test_physical_plot(tmp_path: Path) -> None:
    """Supported physical cells render deterministically without filled empty contours."""
    surface = physical.physical_surface(
        np.array([[-2.0, -0.2, -2.0], [-1.0, 0.2, -2.0]]), np.log([0.5, 0.5])
    )
    target = tmp_path / "physical.png"
    physical.plot_physical(surface, target)
    assert target.read_bytes().startswith(b"\x89PNG")


def test_physical_mass_closure() -> None:
    """All delivery channels contribute to physical joint mass with local ESS."""
    q = np.array([[-2, -0.2, -20], [-2, -0.2, 20], [-1, 0.2, -2]])
    result = physical.physical_surface(q, np.log([0.2, 0.3, 0.5]))
    assert np.sum(result["mass"]) == pytest.approx(1)
    assert sum(s["raw_frames"] for s in result["q_del_strata"]) == 3
    assert sum(
        np.sum(s["joint_mass"]) for s in result["q_del_strata"]
    ) == pytest.approx(1)
    assert max(np.asarray(result["ESS"]).ravel()) == pytest.approx(25 / 13)
    assert result["all_retained_frames"] == 3
    for bad in (np.array([[6.0, 0, 0]]), np.array([[np.nan, 0, 0]]), np.zeros((1, 2))):
        with pytest.raises(ValueError):
            physical.physical_surface(bad, np.zeros(1))


def test_native_pairs(tmp_path: Path, monkeypatch: pytest.MonkeyPatch) -> None:
    """Proton populations retain both starts and exclude exactly first5ps once."""
    bound = []
    for owner in ("OG1", "Nalpha"):
        label = f"activation_04_{owner}"
        row = dict(
            label=label,
            stages=[dict(kind="production"), dict(kind="production")],
            source_lineage={"seed": owner},
        )
        bound.append((f"joint_controls/{label}", ({}, row, tmp_path)))
    bound.append(("context", ({}, dict(label="bridge_context"), tmp_path)))
    calls = []

    def stage(base: Path, row: dict, spec: dict, reference: dict) -> dict:
        calls.append(row["label"])
        return dict(
            values=np.tile([-2.0, -0.1, -2.0], (100, 1)),
            original_rows=[
                dict(
                    hg1_owner=1 if i < 50 else 2, r_og1_hg1=1.0, r_c_n=1.4, r_c_og1=3.0
                )
                for i in range(100)
            ],
        )

    monkeypatch.setattr(physical, "accepted_stage", stage)
    result = physical.native_pairs(bound, {k: 10 for k, _ in bound}, {})
    assert len(result["histories"]) == 2 and len(calls) == 4
    assert result["pairs"]["activation_04"]["biased_q_act_total_variation"] == 0
    h = next(iter(result["histories"].values()))
    assert h["retained_frames"] == 100 and h["hg1_native_owner_changes"] == 1
    assert h["delivery_reactant_CN_intact"]["retained_frames"] == 100
    assert not result["owner_transitions_required_per_restrained_window"]
    with pytest.raises(ValueError, match="count closure"):
        physical.native_pairs(bound, {k: 15 for k, _ in bound}, {})

    def overflow(base: Path, row: dict, spec: dict, reference: dict) -> dict:
        block = stage(base, row, spec, reference)
        block["values"][:, 1] = 6
        return block

    monkeypatch.setattr(physical, "accepted_stage", overflow)
    with pytest.raises(ValueError, match="overflow"):
        physical.native_pairs(bound, {k: 10 for k, _ in bound}, {})
