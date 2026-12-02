"""Verify each immutable input once per explicitly bounded scheduler sweep."""

from contextlib import contextmanager
import hashlib
from pathlib import Path
from typing import Iterator

_EXPECTED: dict[str, str] | None = None
_RAW: dict[str, str] | None = None


@contextmanager
def verification_sweep() -> Iterator[None]:
    """Create an input cache and discard it even when verification fails."""
    global _EXPECTED, _RAW
    if _EXPECTED is not None:
        raise RuntimeError("Nested verification sweeps are forbidden")
    _EXPECTED = {}
    _RAW = {}
    try:
        yield
    finally:
        _EXPECTED = None
        _RAW = None


def verify_input_hashes(hashes: dict[str, str]) -> None:
    """Reject changed or contradictory inputs within the current sweep.

    Args:
        hashes: Explicit input paths and expected SHA-256 identities.

    This function never verifies receipts or output artifacts. Those remain
    freshly checked by the unchanged ``verify_hashes`` implementation.
    """
    if _EXPECTED is None or _RAW is None:
        raise RuntimeError("Input verification requires an explicit sweep")
    for raw, expected in hashes.items():
        if raw in _RAW:
            if _RAW[raw] != expected:
                raise ValueError(f"Conflicting expected input hash: {raw}")
            continue
        path = str(Path(raw).resolve(strict=True))
        if path in _EXPECTED:
            if _EXPECTED[path] != expected:
                raise ValueError(f"Conflicting expected input hash: {raw}")
            _RAW[raw] = expected
            continue
        with Path(path).open("rb") as stream:
            actual = hashlib.file_digest(stream, "sha256").hexdigest()
        if actual != expected:
            raise ValueError(f"Hash mismatch: {raw}")
        _EXPECTED[path] = expected
        _RAW[raw] = expected
