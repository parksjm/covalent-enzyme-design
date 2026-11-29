"""Behavior tests for exact worker inventories and once-only production discard."""

import json
from pathlib import Path

import numpy as np
import pytest

import collection as c


def save(path: Path, value: dict) -> None:
    """Write one temporary native-like record."""
    path.parent.mkdir(parents=True, exist_ok=True)
    path.write_text(json.dumps(value))


@pytest.fixture
def pilot(tmp_path: Path) -> tuple:
    """Create one fixed named-bias pilot with three production stages."""
    bias = dict(
        feature_names=["q_acyl", "q_del"],
        centers_A=[-0.5, -1.9],
        force_constants=[25, 25],
        outer_extent_A=10,
    )
    stages = [
        dict(label="equil", kind="equil", steps=2000, bias=bias, pmf_included=False)
    ]
    stages += [
        dict(
            label=f"prod{i}",
            kind="production",
            steps=10000,
            bias=bias,
            pmf_included=True,
        )
        for i in range(3)
    ]
    row = dict(
        label="original",
        bias=bias,
        stages=stages,
        source_lineage={"start": "original"},
        validation=dict(expected_tracked_hydrogen_owners=[13905] * 3),
    )
    ref = dict(
        temperature_K=300, physical_hamiltonian_sha256="a" * 64, diagnostic_columns=[]
    )
    cfg = dict(ref, windows=[row])
    prepared = tmp_path / "prepared.json"
    save(prepared, cfg)
    reg = dict(
        cohorts=[
            dict(
                prepared=str(prepared),
                sha256=c.digest(prepared),
                workers=1,
                labels=["original"],
            )
        ],
        expected_workers=1,
    )
    return cfg, row, tmp_path, ref, reg


def block(index: int, length: int = 100) -> dict:
    """Return independently identified synthetic chronological observations."""
    rows = []
    for j in range(length):
        rows.append(
            dict(
                time_ps=5 + index * 5 + (j + 1) * 0.05,
                hg1_owner=13905,
                nalpha_h1_owner=13905,
                nalpha_h2_owner=13905,
                **{
                    k: 1.0
                    for k in (
                        "r_c_n",
                        "r_c_og1",
                        "r_og1_hg1",
                        "r_nleave_hg1",
                        "r_nalpha_h1",
                        "r_nalpha_h2",
                    )
                },
            )
        )
    return dict(
        window="original",
        values=np.full((length, 3), index, dtype=float),
        sampled_duration_ps=length / 20,
        original_rows=rows,
        source_sha256={str(index): str(index)},
        receipt_sha256=str(index),
        parity={},
    )


def test_plans_exact_inventory(pilot: tuple) -> None:
    """Changed hashes, physical models and declared labels cannot silently pool."""
    cfg, row, base, ref, reg = pilot
    assert c.plans(reg, ref)[0][1] == row
    reg["expected_workers"] = 2
    with pytest.raises(ValueError, match="inventory"):
        c.plans(reg, ref)
    reg["expected_workers"] = 1
    reg["cohorts"][0]["labels"] = ["wrong"]
    with pytest.raises(ValueError, match="physical"):
        c.plans(reg, ref)
    reg["cohorts"][0]["sha256"] = "wrong"
    with pytest.raises(ValueError, match="identity"):
        c.plans(reg, ref)


def test_stage_uses_declared_feature_pair(
    pilot: tuple, monkeypatch: pytest.MonkeyPatch
) -> None:
    """Native parity receives qdel, rather than silently interpreting it as qact."""
    _, row, base, ref, _ = pilot
    data = block(0)
    monkeypatch.setattr(c, "load_block", lambda *a, **kw: data)
    seen = []
    monkeypatch.setattr(
        c, "validate_parity", lambda b, bias: seen.append(bias.feature_names) or {}
    )
    assert c.accepted_stage(base, row, row["stages"][1], ref)["parity"] == {}
    assert seen == [["q_acyl", "q_del"]]
    data["window"] = "other"
    with pytest.raises(ValueError, match="another"):
        c.accepted_stage(base, row, row["stages"][1], ref)
    data["window"] = "original"
    data["sampled_duration_ps"] = 1
    with pytest.raises(ValueError, match="duration"):
        c.accepted_stage(base, row, row["stages"][1], ref)


def test_once_only_discard_and_duplicate_guard(
    pilot: tuple, monkeypatch: pytest.MonkeyPatch
) -> None:
    """The first production block alone is discarded; both later blocks survive."""
    cfg, row, base, ref, _ = pilot
    monkeypatch.setattr(
        c, "accepted_stage", lambda b, r, s, ref: block(int(s["label"][-1]))
    )
    workers = [(cfg, row, base)]
    result = c.collect(workers, ref, 15)
    assert result["counts"].tolist() == [200]
    assert np.all(result["q"][:100] == 1) and np.all(result["q"][100:] == 2)
    assert c.collect(workers, ref, 10)["counts"].tolist() == [100]
    with pytest.raises(ValueError, match="authorized"):
        c.collect(workers, ref, 20)
    with pytest.raises(ValueError, match="Duplicate"):
        c.collect(workers * 2, ref, 10)


def test_geometry_and_terminal_failure_visibility(
    pilot: tuple, monkeypatch: pytest.MonkeyPatch
) -> None:
    """Failed workers remain explicit; accepted geometry is reported without censorship."""
    cfg, row, base, ref, _ = pilot
    data = block(0, 20)
    data["original_rows"][0]["hg1_owner"] = 13916
    summary = c.geometry_summary(data, [13905] * 3)
    assert summary["frames_matching_expected_inventory"] == 19
    assert summary["observed_owner_counts"]["hg1_owner"]["13916"] == 1
    save(base / "original/equil/analysis_acceptance.json", {})
    save(
        base / "original/window_status.json",
        dict(status="failed", error="native SCC failure"),
    )
    save(base / "original/job/status.json", dict(exit_status=1))
    save(base / "original/equil/analysis_outcome.json", dict(status="failed"))
    monkeypatch.setattr(c, "accepted_stage", lambda *args: data)
    geometry, failures, progress = c.inventories([(cfg, row, base)], ref)
    assert len(geometry) == 1 and len(failures) == 3 and list(progress.values()) == [0]
    save(base / "original/window_status.json", dict(status="completed"))
    assert any("error" in x for x in c.inventories([(cfg, row, base)], ref)[1])
    save(base / "original/prod1/analysis_acceptance.json", {})
    with pytest.raises(ValueError, match="Noncontiguous"):
        c.inventories([(cfg, row, base)], ref)
