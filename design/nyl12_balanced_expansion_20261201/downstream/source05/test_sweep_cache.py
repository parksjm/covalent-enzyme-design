"""Check input cache lifetime while preserving fresh scientific evidence checks."""

import hashlib
import importlib.util
from pathlib import Path

import pytest

from sweep_cache import verification_sweep, verify_input_hashes


def digest(path: Path) -> str:
    """Return a fixture's actual digest."""
    return hashlib.sha256(path.read_bytes()).hexdigest()


def test_deduplicates_only_inside_one_sweep(tmp_path: Path) -> None:
    path = tmp_path / "input"
    path.write_text("first")
    pins = {str(path): digest(path)}
    with verification_sweep():
        verify_input_hashes(pins)
        path.write_text("changed")
        verify_input_hashes(pins)
    with verification_sweep(), pytest.raises(ValueError, match="Hash mismatch"):
        verify_input_hashes(pins)


def test_conflicting_expected_hash_and_path_alias(tmp_path: Path) -> None:
    path = tmp_path / "input"
    path.write_text("first")
    alias = tmp_path / "alias"
    alias.symlink_to(path)
    with verification_sweep():
        verify_input_hashes({str(path): digest(path)})
        verify_input_hashes({str(alias): digest(path)})
        with pytest.raises(ValueError, match="Conflicting"):
            verify_input_hashes({str(path): "0" * 64})
        with pytest.raises(ValueError, match="Conflicting"):
            verify_input_hashes({str(tmp_path / "." / "input"): "0" * 64})


def test_explicit_lifetime_and_failure_reset(tmp_path: Path) -> None:
    with pytest.raises(RuntimeError, match="explicit sweep"):
        verify_input_hashes({})
    with verification_sweep():
        with pytest.raises(RuntimeError, match="Nested"):
            with verification_sweep():
                pass
        with pytest.raises(FileNotFoundError):
            verify_input_hashes({str(tmp_path / "missing"): "0" * 64})
    with verification_sweep():
        verify_input_hashes({})


def test_artifact_verification_remains_fresh(tmp_path: Path) -> None:
    source = Path(__file__).with_name("design_pipeline_manifest.py")
    spec = importlib.util.spec_from_file_location("test_manifest", source)
    assert spec is not None and spec.loader is not None
    module = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(module)
    artifact = tmp_path / "artifact"
    artifact.write_text("first")
    pins = {str(artifact): digest(artifact)}
    with verification_sweep():
        verify_input_hashes(pins)
        module.verify_hashes(pins)
        artifact.write_text("changed")
        with pytest.raises(ValueError, match="Hash mismatch"):
            module.verify_hashes(pins)
