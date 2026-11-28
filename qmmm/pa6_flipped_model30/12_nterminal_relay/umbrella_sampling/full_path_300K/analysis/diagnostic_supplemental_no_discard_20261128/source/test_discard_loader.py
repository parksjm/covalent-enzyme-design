"""Check isolated discard changes against immutable real-native block evidence."""

from __future__ import annotations
import json
from pathlib import Path
import numpy as np
import pytest
from nyl12_covalent.relay_pooled_sources import BASE, load_cohort, checkpoint_receipts


def adapter(tmp_path: Path, group: str) -> Path:
    """Create a one-window view of immutable native input for focused checks."""
    original = BASE / group / "prepared.json"
    data = json.loads(original.read_text())
    data["windows"] = data["windows"][:1]
    label = data["windows"][0]["label"]
    (tmp_path / label).symlink_to(original.parent / label, target_is_directory=True)
    path = tmp_path / "prepared.json"
    path.write_text(json.dumps(data))
    return path


def reference() -> dict:
    """Read exact accepted original80ps physical contract."""
    return json.loads(
        (
            BASE
            / "analysis/main100_continuation_20261127/current_ext100/checkpoint_062_main80ps_supplement43/sources.json"
        ).read_text()
    )["config"]


def test_zero_discard_recovers_exact_initial_block(tmp_path: Path) -> None:
    """Default5ps output remains exact suffix of otherwise identical0ps output."""
    prepared = adapter(tmp_path, "activation_support_20261127")
    ordinary = load_cohort(prepared, 15, reference(), "grid", 1)
    allproduction = load_cohort(prepared, 15, reference(), "grid", 1, discard_ps=0)
    assert ordinary is not None and allproduction is not None
    assert ordinary["counts"].tolist() == [200]
    assert allproduction["counts"].tolist() == [300]
    np.testing.assert_array_equal(ordinary["q"], allproduction["q"][100:])
    assert ordinary["proofs"] == allproduction["proofs"]
    assert ordinary["states"][0]["discard_once_ps"] == 5
    assert allproduction["states"][0]["discard_once_ps"] == 0
    assert len(allproduction["samples"]) == 300


def test_first5ps_new_boundary_has100_native_frames(tmp_path: Path) -> None:
    """Common5ps uses production only and retains unchanged native parity proofs."""
    prepared = adapter(tmp_path, "activation_support_boundary_20261128")
    result = load_cohort(prepared, 5, reference(), "boundary", 1, discard_ps=0)
    assert result is not None
    assert result["counts"].tolist() == [100]
    assert len(result["proofs"]) == 1
    assert result["states"][0]["production_horizon_ps"] == 5
    assert result["proofs"][0]["parity"]["evaluated_frames"] == 99


@pytest.mark.parametrize("discard", [-5, 1, 10])
def test_invalid_discard_fails(discard: int) -> None:
    """Unsupported discards fail before any native source is read."""
    with pytest.raises(ValueError, match="discard"):
        load_cohort(Path("/unused"), 15, {}, "unused", 1, discard_ps=discard)


@pytest.mark.parametrize("horizon", [0, 6])
def test_invalid_horizon_fails(horizon: int) -> None:
    """Only complete5ps prefixes are admitted."""
    with pytest.raises(ValueError, match="horizon"):
        checkpoint_receipts(Path("/unused"), "unused", horizon)
