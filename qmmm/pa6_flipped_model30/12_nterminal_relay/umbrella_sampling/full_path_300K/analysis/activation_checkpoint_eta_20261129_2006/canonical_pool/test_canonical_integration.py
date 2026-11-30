"""Canonical mixed-prefix pool through genuine estimator and all writer renderers."""

import json
from pathlib import Path

import numpy as np

from canonical_merge import merge
from recovery_checkpoint import write_checkpoint
from test_canonical import pool


def test_merged_data_real_writer(tmp_path: Path) -> None:
    """Fit genuine global MBAR after exact replacement and retain actual state counts."""
    analysis = Path(__file__).resolve().parents[2]
    sources = analysis / "latest_refresh_20261129_1800/sources.json"
    config = json.loads(sources.read_text())["config"]
    reference = np.array(config["path_3cv_A"])
    t = np.linspace(0.001, len(reference) - 1.001, 200)
    coordinates = np.column_stack(
        [np.interp(t, np.arange(len(reference)), reference[:, i]) for i in range(3)]
    )
    bias = dict(
        feature_names=["q_acyl", "q_act", "q_del"],
        centers_A=[0, 0, 0],
        force_constants=[0.01, 0.01, 0.01],
        outer_extent_A=10.0,
    )
    baseline, update, added = pool(), pool(n=200, horizon=15), pool("added")
    for data in (baseline, update, added):
        data["config"] = config
        data["states"][0]["bias"] = bias
        data["q"] = coordinates[: len(data["q"])].copy()
    data = merge(baseline, [update, added], {"replace"})
    frozen = tmp_path / "frozen"
    frozen.mkdir()
    (frozen / "sources.json").write_text(sources.read_text())
    np.savez(frozen / "weights.npz", q=baseline["q"], counts=baseline["counts"])
    output = tmp_path / "result"
    write_checkpoint(data, [], {}, frozen, output, conditional_ci=False)
    acceptance = json.loads((output / "acceptance.json").read_text())
    point = json.loads((output / "point.json").read_text())
    assert acceptance["process_complete"] is True
    assert point["states"] == 2
    assert point["frames"] == 300
    for name in ("relay_full_path.png", "relay_full_path.pdf", "physical_joint.png"):
        assert (output / name).stat().st_size > 0
    assert not (output / "conditional_ci.json").exists()
