"""Behavior tests for old/new state closure and prospective uncertainty gates."""

import json
from pathlib import Path

import numpy as np
import pytest

import checkpoint as cp


@pytest.mark.parametrize("horizon", [10, 15])
def test_global_checkpoint_count_and_ci_gate(
    tmp_path: Path, monkeypatch: pytest.MonkeyPatch, horizon: int
) -> None:
    """All146 histories enter one fit; a one-block new history never enters CI."""
    frozen = tmp_path / "frozen"
    frozen.mkdir()
    bias = dict(feature_names=["q_acyl", "q_act"])
    states = [dict(state_id=f"old/{i}", bias=bias) for i in range(122)]
    (frozen / "sources.json").write_text(json.dumps(dict(config={}, states=states)))
    np.savez(frozen / "weights.npz", q=np.zeros((24400, 3)), counts=np.full(122, 200))
    n = (horizon - 5) * 20
    new = dict(
        q=np.ones((24 * n, 3)),
        counts=np.full(24, n),
        proofs=[],
        states=[
            dict(state_id=f"new/{i}", bias=dict(feature_names=["q_acyl", "q_del"]))
            for i in range(24)
        ],
    )
    monkeypatch.setattr(cp, "collect", lambda *args: new)
    captured = []

    def fit(data: dict) -> tuple:
        captured.append(data)
        count = len(data["q"])
        return (
            dict(connected=True, f_k=np.zeros(146)),
            {},
            np.zeros((146, count)),
            np.full(count, -np.log(count)),
        )

    monkeypatch.setattr(cp, "point", fit)
    monkeypatch.setattr(cp, "plot_report", lambda *args: None)
    bootstraps = []
    monkeypatch.setattr(
        cp, "paired_bootstrap", lambda *a, **kw: bootstraps.append(kw) or {}
    )
    output = tmp_path / "out"
    cp.run_checkpoint([None] * 24, frozen, output, horizon)
    assert len(captured[0]["states"]) == 146
    assert captured[0]["counts"].tolist() == [200] * 122 + [n] * 24
    assert captured[0]["bootstrap_eligible"] == (horizon == 15)
    assert len(bootstraps) == int(horizon == 15)
    if bootstraps:
        assert bootstraps[0] == dict(chunk=100, replicates=200, workers=4)
    result = json.loads((output / "cross_bias_acceptance.json").read_text())
    assert result["silent_drops"] == 0 and result["matrix_shape"][0] == 146
    new["counts"][0] = 0
    with pytest.raises(ValueError, match="closure"):
        cp.run_checkpoint([None] * 24, frozen, tmp_path / "bad", horizon)
