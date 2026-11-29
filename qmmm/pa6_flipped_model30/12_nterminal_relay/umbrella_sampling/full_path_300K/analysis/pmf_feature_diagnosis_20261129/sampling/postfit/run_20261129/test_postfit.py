"""Verify physical cell conservation, immutable alignment and bounded reporting."""

import csv
import json
from pathlib import Path

import numpy as np
import pytest

import postfit_report as p


def test_cell_mass_ess_zero_and_overflow() -> None:
    """Known cell weights conserve probability and expose zero/poor-support cells."""
    q = np.array([[0.1, 0.2, 0.2], [0.2, 0.2, 0.2], [1.1, 1.1, 1.1]])
    edges = (np.array([0, 1, 2]), np.array([0, 1, 2]))
    result = p.grid_statistics(q, np.array([0.1, 0.2, 0.7]), 1, edges, 0.4)
    assert np.isclose(result["mass"].sum(), 1)
    assert result["count"].sum() == 3 and result["zero_count"].sum() == 2
    assert np.isclose(result["ess"][0, 0], 1.8)
    assert np.isclose(result["free_energy"][0, 0], -p.KT * np.log(0.3 / 0.4))
    assert result["low_ess"].sum() == 2
    q[0, 0] = 2
    with pytest.raises(ValueError, match="register grid extension"):
        p.grid_statistics(q, np.array([0.1, 0.2, 0.7]), 1, edges, 0.4)
    q[0, 0] = 0.1
    with pytest.raises(ValueError, match="Invalid"):
        p.grid_statistics(q, np.array([0.1, 0.2, 0.7]), 1, edges, 0)


@pytest.fixture
def accepted_pool(tmp_path: Path) -> tuple:
    """Create122+24history accepted fixture with native feature-table provenance."""
    frozen, checkpoint = tmp_path / "frozen", tmp_path / "checkpoint"
    frozen.mkdir()
    checkpoint.mkdir()
    old_q = np.tile([-1.6, -1.0, -1.0], (122, 1))
    np.savez(frozen / "weights.npz", q=old_q, counts=np.ones(122, int))
    distances = dict(
        r_c_n=np.full(122, 1.4),
        r_c_og1=np.full(122, 3.0),
        r_og1_hg1=np.ones(122),
        r_nleave_hg1=np.full(122, 3.0),
        r_nalpha_hg1=np.full(122, 2.0),
        hg1_owner=np.full(122, 13916),
        nalpha_h1_owner=np.full(122, 13905),
        nalpha_h2_owner=np.full(122, 13905),
    )
    np.savez(tmp_path / "distances.npz", **distances)
    np.savez(tmp_path / "masks.npz", ES_contact=np.ones(122, bool))
    states, proofs = [], []
    for j in range(24):
        state_id = f"new/state{j}"
        states.append(
            dict(
                state_id=state_id,
                retained_frames=100,
                bias=dict(
                    centers_A=[-1.6, -1 + (j // 2) * 0.1], force_constants=[25, 25]
                ),
            )
        )
        for i in range(2):
            csv_path = tmp_path / f"{j}_{i}.csv"
            row = {k: float(v[0]) for k, v in distances.items() if k != "r_nalpha_hg1"}
            row.update(q_acyl_A=-1.6, q_act_A=-1.0, q_del_A=-1.0)
            with csv_path.open("w", newline="") as stream:
                writer = csv.DictWriter(stream, fieldnames=list(row))
                writer.writeheader()
                writer.writerows([row] * 100)
            proofs.append(
                dict(
                    state_id=state_id, source_sha256={str(csv_path): p.digest(csv_path)}
                )
            )
    request = dict(new_states=states, new_proofs=proofs)
    (checkpoint / "request.json").write_text(json.dumps(request))
    (checkpoint / "acceptance.json").write_text(
        json.dumps(dict(process_complete=True, new_histories=24))
    )
    (checkpoint / "point.json").write_text(
        json.dumps(dict(overlap=np.eye(146).tolist()))
    )
    counts = np.r_[np.ones(122, int), np.full(24, 100)]
    q = np.tile(old_q[0], (counts.sum(), 1))
    np.savez(
        checkpoint / "weights.npz",
        q=q,
        counts=counts,
        logweights=np.full(len(q), -np.log(len(q))),
    )
    grid = tmp_path / "grid.npz"
    np.savez(
        grid,
        q_acyl_edges=np.arange(-2, 0.10001, 0.1),
        second_edges=np.arange(-1.5, 0.10001, 0.1),
    )
    config = dict(
        frozen=str(frozen),
        distances=str(tmp_path / "distances.npz"),
        old_masks=str(tmp_path / "masks.npz"),
        grids=[("q_act", 1, str(grid)), ("q_del", 2, str(grid))],
    )
    return checkpoint, config, tmp_path


def test_physical_report_full_alignment_and_basin_mass(
    accepted_pool: tuple, monkeypatch: pytest.MonkeyPatch
) -> None:
    """All registered frames survive and unchanged ES chemistry integrates to one."""
    checkpoint, config, tmp = accepted_pool
    monkeypatch.setattr(p, "figures", lambda *args: None)
    output = tmp / "report"
    p.report(checkpoint, config, output)
    result = json.loads((output / "physical_populations.json").read_text())
    assert np.isclose(result["common_ES_mass"], 1)
    assert np.isclose(sum(result["populations"].values()), 1)
    assert len(result["windows"]) == 24 and len(result["pairs"]) == 276
    chart = np.load(output / "physical_q_act.npz")
    assert chart["count"].sum() == 2522 and np.isclose(chart["mass"].sum(), 1)
    source = tmp / "0_0.csv"
    source.write_text(source.read_text() + "\n")
    with pytest.raises(ValueError, match="CSV changed"):
        p.physical_arrays(checkpoint, Path(config["frozen"]), Path(config["distances"]))


@pytest.mark.parametrize("failure", [False, True])
def test_waiter_completion_and_upstream_failure(
    tmp_path: Path, monkeypatch: pytest.MonkeyPatch, failure: bool
) -> None:
    """Reporter never launches a fit and terminates on explicit upstream failure."""
    sidecar = tmp_path / "sidecar"
    sidecar.mkdir()
    if failure:
        (sidecar / "monitor_status.json").write_text(json.dumps(dict(status="failed")))
    else:
        for ps in (10, 15):
            folder = sidecar / f"production_{ps}ps"
            folder.mkdir()
            (folder / "acceptance.json").write_text("{}")
    config = tmp_path / "config.json"
    config.write_text(json.dumps(dict(sidecar=str(sidecar), pinned_sha256={})))
    monkeypatch.setattr(p, "WORK", tmp_path)
    monkeypatch.setattr(p, "journal", lambda *args: None)
    reports = []
    monkeypatch.setattr(p, "report", lambda *args: reports.append(args[0]))
    if failure:
        with pytest.raises(ValueError, match="Upstream"):
            p.main(config)
        assert not reports
    else:
        p.main(config)
        assert len(reports) == 2
    assert json.loads((tmp_path / "status.json").read_text())["status"] == (
        "failed" if failure else "completed"
    )
