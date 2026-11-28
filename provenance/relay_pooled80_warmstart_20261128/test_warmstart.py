"""Qualify numerical offsets independently from statistical resampling."""

from __future__ import annotations
import importlib.util
from pathlib import Path
import sys
from unittest.mock import patch
import numpy as np
import pytest

PATH = (
    Path(__file__).parent / "source_snapshot/nyl12_covalent/relay_pooled_estimator.py"
)
NAME = "nyl12_covalent._warmstart_test_overlay"
SPEC = importlib.util.spec_from_file_location(NAME, PATH)
assert SPEC is not None and SPEC.loader is not None
estimator = importlib.util.module_from_spec(SPEC)
sys.modules[NAME] = estimator
SPEC.loader.exec_module(estimator)


@pytest.mark.parametrize(
    "bad", [[], [0], [0, 1, 2], [[0, 1]], [0, float("nan")], [float("inf"), 0]]
)
def test_reject_wrong_point_offsets(bad: list) -> None:
    """A stale-size or nonfinite full-point cache must fail explicitly."""
    with pytest.raises(ValueError, match="one finite value/state"):
        estimator.validated_initial_f_k(np.array([200, 200]), np.array(bad))


def test_point_offsets_copied_at_each_refit() -> None:
    """MBAR receives only a private numerical initializer and the actual resample."""
    reduced = np.arange(800, dtype=float).reshape(2, 400) / 100
    counts = np.array([200, 200])
    offsets = np.array([0.0, 0.8])
    seen = []

    class FakeMBAR:
        def __init__(self, u: np.ndarray, n: np.ndarray, **kwargs: object) -> None:
            seen.append((u.copy(), n.copy(), dict(kwargs)))
            init = kwargs["initial_f_k"]
            assert np.array_equal(init, offsets)
            init[:] = -999
            self.f_k = np.zeros(2)

        def compute_overlap(self) -> dict:
            return {"matrix": np.full((2, 2), 0.5)}

    with patch.object(estimator, "MBAR", FakeMBAR):
        estimator.initialize(reduced, counts, {}, offsets)
        for seed in (19, 20):
            estimator.draw((100, seed))
    assert len(seen) == 2
    for (u, n, kw), seed in zip(seen, (19, 20), strict=True):
        ids = estimator.resampled_indices(counts, 100, seed)
        np.testing.assert_array_equal(u, reduced[:, ids])
        np.testing.assert_array_equal(n, counts)
        assert kw["solver_protocol"] == "robust"
        assert "logweights" not in kw
    np.testing.assert_array_equal(offsets, [0, 0.8])
    np.testing.assert_array_equal(estimator._WORK[3], offsets)


def test_same200_seeds_and_offsets_each_draw(monkeypatch: pytest.MonkeyPatch) -> None:
    """Warm starts preserve independent lineage draws and all200 paired projections."""
    counts = np.array([200, 200])
    reduced = np.arange(800).reshape(2, 400)
    offsets = np.array([0.0, 0.5])
    seen = []
    p = dict(
        values=np.tile(np.repeat([0.0, 1.0], 100), 2),
        mask=np.ones(400, bool),
        edges=np.array([-0.5, 0.5, 1.5]),
        reference=0,
    )

    def fit(
        u: np.ndarray, n: np.ndarray, initial_f_k: np.ndarray | None = None
    ) -> tuple:
        seen.append((u.copy(), initial_f_k.copy()))
        return np.full(400, -np.log(400)), dict(connected=True)

    monkeypatch.setattr(estimator, "fit_logweights", fit)
    result = estimator.paired_bootstrap(
        reduced, counts, dict(first=p, second=p), 100, workers=1, initial_f_k=offsets
    )
    assert len(seen) == 200 and result["first"] == result["second"]
    for (u, initial), seed in zip(
        seen, np.random.SeedSequence(20261127).generate_state(200), strict=True
    ):
        np.testing.assert_array_equal(
            u, reduced[:, estimator.resampled_indices(counts, 100, int(seed))]
        )
        np.testing.assert_array_equal(initial, offsets)


def test_real_cold_warm_weight_parity() -> None:
    """On a small real fit, numerical initialization leaves full fitted weights equal."""
    x = np.linspace(-2, 2, 400)
    reduced = np.array([(x + 0.3) ** 2, (x - 0.3) ** 2])
    counts = np.array([200, 200])
    cold, fit = estimator.fit_logweights(reduced, counts)
    warm, other = estimator.fit_logweights(reduced, counts, initial_f_k=fit["f_k"])
    np.testing.assert_allclose(cold, warm, atol=1e-9, rtol=0)
    np.testing.assert_allclose(fit["f_k"], other["f_k"], atol=1e-9, rtol=0)
    assert estimator.validated_initial_f_k(counts, None) is None


def test_uninitialized_and_invalid_protocol() -> None:
    """Uninitialized workers and changed replicate counts fail explicitly."""
    with patch.object(estimator, "_WORK", None):
        with pytest.raises(RuntimeError):
            estimator.draw((100, 1))
    with pytest.raises(ValueError):
        estimator.paired_bootstrap(
            np.zeros((2, 400)), np.array([200, 200]), {}, 100, replicates=199
        )


def test_upstream_handshake_complete_and_failures(tmp_path: Path) -> None:
    """A new exact runner must finish all prescribed groups before queue release."""
    import json
    from upstream_handshake import upstream_ready

    status = tmp_path / "status.json"
    progress = tmp_path / "progress.json"
    group = tmp_path / "group.json"
    config = tmp_path / "config.json"
    config.write_text(
        json.dumps(
            dict(
                status=str(status),
                progress=str(progress),
                runner="runner.py",
                group_files=[str(group)],
            )
        )
    )

    def save(exit_status: int | None, runner: str = "runner.py") -> None:
        status.write_text(json.dumps(dict(command=[runner], exit_status=exit_status)))

    save(None)
    assert not upstream_ready(config)
    save(0, "wrong.py")
    with pytest.raises(ValueError, match="identity"):
        upstream_ready(config)
    save(1)
    with pytest.raises(RuntimeError):
        upstream_ready(config)
    save(0)
    progress.write_text(
        json.dumps(dict(process_complete=True, completed_chunks_frames=["100", "50"]))
    )
    group.write_text(json.dumps(dict(hard=dict(replicates_pmf=[[1]] * 200))))
    assert upstream_ready(config)
    group.write_text(json.dumps(dict(hard=dict(replicates_pmf=[[1]] * 199))))
    with pytest.raises(ValueError, match="all200"):
        upstream_ready(config)
    progress.write_text(
        json.dumps(dict(process_complete=False, completed_chunks_frames=["100"]))
    )
    with pytest.raises(ValueError, match="missing"):
        upstream_ready(config)
