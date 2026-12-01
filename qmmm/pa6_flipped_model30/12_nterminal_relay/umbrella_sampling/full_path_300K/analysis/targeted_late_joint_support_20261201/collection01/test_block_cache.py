"""Accepted sourceproof, artifact identity and cache-corruption rejection tests."""

from __future__ import annotations

import json
from pathlib import Path
import numpy as np
import pytest

import block_cache
from nyl12_covalent.neb_umbrella_campaign import digest

BIAS = dict(
    feature_names=["q_acyl", "q_act"],
    centers_A=[0.0, 0.0],
    force_constants=[25.0, 25.0],
    outer_extent_A=10.0,
)


@pytest.fixture
def native(tmp_path: Path, monkeypatch: pytest.MonkeyPatch) -> tuple:
    """Provide small source-bound native evidence with controlled parsing boundary."""
    prepared = tmp_path / "prepared.json"
    prepared.write_text(json.dumps(dict(windows=[dict(label="test")])))
    stage = tmp_path / "stage"
    stage.mkdir()
    (stage / "run.mdin").write_text("ntwx=100,\n")
    (stage / "analysis_acceptance.json").write_text("{}")
    (stage / "trajectory.nc").write_bytes(b"fixture native artifact")
    source = dict(
        prepared_sha256=digest(prepared),
        native_artifacts_sha256={
            "stage/trajectory.nc": digest(stage / "trajectory.nc")
        },
    )
    (stage / "sourceproof.json").write_text(json.dumps(source))
    values = dict(
        window="test",
        values=np.zeros((20, 3)),
        original_rows=[dict(time_ps=0.05 * (i + 1)) for i in range(20)],
        source_sha256={"fixture.csv": "a"},
        sampled_duration_ps=1.0,
    )
    monkeypatch.setattr(block_cache, "load_block", lambda *a, **k: values)
    monkeypatch.setattr(
        block_cache, "validate_parity", lambda *a, **k: dict(passed=True)
    )
    spec = dict(
        input=str(stage / "run.mdin"), steps=2000, bias=BIAS, pmf_included=False
    )
    reference = dict(
        temperature_K=300.0, physical_hamiltonian_sha256="f" * 64, diagnostic_columns=[]
    )
    return prepared, stage, spec, reference, values


def test_export_immutable_reuse_and_corruption(native: tuple, tmp_path: Path) -> None:
    """Valid source exports once and reuses only identical evidence and values."""
    prepared, stage, spec, ref, values = native
    output = tmp_path / "cache"
    first = block_cache.export_stage(prepared, spec, ref, output)
    assert first == block_cache.export_stage(prepared, spec, ref, output)
    assert first["native"]["frames"] == 20
    assert block_cache.read_cache(output)[0].shape == (20, 3)
    (output / "values.npz").write_bytes(b"changed")
    with pytest.raises(ValueError, match="identity"):
        block_cache.export_stage(prepared, spec, ref, output)


@pytest.mark.parametrize(
    "mode", ["prepared", "lineage", "frames", "artifact", "parity"]
)
def test_export_rejects_scientific_source_changes(
    native: tuple, tmp_path: Path, monkeypatch: pytest.MonkeyPatch, mode: str
) -> None:
    """Mismatched roots, lineage, frame counts, raw artifacts and parity fail closed."""
    prepared, stage, spec, ref, values = native
    if mode == "prepared":
        prepared.write_text(json.dumps(dict(windows=[dict(label="changed")])))
    if mode == "lineage":
        values["window"] = "different"
    if mode == "frames":
        spec["steps"] = 10000
    if mode == "artifact":
        (stage / "trajectory.nc").write_bytes(b"changed")
    if mode == "parity":

        def reject(*args: object, **kwargs: object) -> dict:
            raise ValueError("Native parity failed")

        monkeypatch.setattr(block_cache, "validate_parity", reject)
    with pytest.raises(ValueError):
        block_cache.export_stage(prepared, spec, ref, tmp_path / "cache")


@pytest.mark.parametrize("mode", ["shape", "clock"])
def test_cached_shape_clock_fail(tmp_path: Path, mode: str) -> None:
    """An authentic digest alone cannot validate malformed physical/cache arrays."""
    times = np.arange(20) * (0.1 if mode == "clock" else 0.05)
    np.savez_compressed(
        tmp_path / "values.npz",
        q=np.zeros((20, 2 if mode == "shape" else 3)),
        time_ps=times,
    )
    proof = dict(
        values_sha256=digest(tmp_path / "values.npz"),
        native=dict(frames=20, frame_stride=100),
    )
    (tmp_path / "cache.json").write_text(json.dumps(proof))
    with pytest.raises(ValueError):
        block_cache.read_cache(tmp_path)


def test_explicit_canary_stride(native: tuple, tmp_path: Path) -> None:
    """Preserve ten actual short-canary frames and native time cadence."""
    prepared, stage, spec, ref, values = native
    (stage / "run.mdin").write_text("ntwx=10,\n")
    spec["steps"] = 100
    values["values"] = np.zeros((10, 3))
    values["original_rows"] = [dict(time_ps=0.005 * (i + 1)) for i in range(10)]
    output = tmp_path / "cache"
    proof = block_cache.export_stage(prepared, spec, ref, output, frame_stride=10)
    assert proof["native"]["frame_stride"] == 10
    assert block_cache.read_cache(output)[0].shape == (10, 3)
    with pytest.raises(ValueError, match="stride"):
        block_cache.export_stage(
            prepared, spec, ref, tmp_path / "bad", frame_stride=100
        )
