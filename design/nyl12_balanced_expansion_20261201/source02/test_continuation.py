"""Exercise actual exclusive receipt writing after the missing-parent failure."""

from __future__ import annotations

import hashlib
import json
from pathlib import Path
import sys

sys.path.insert(0, str(Path(__file__).resolve().parent))
from finalize_generation import precursor_hash, write_receipts  # noqa: E402


def test_missing_receipt_parent_created(tmp_path: Path) -> None:
    """A real missing directory is created and a source-bound receipt is persisted."""
    record = {
        "candidate_id": "balanced_001",
        "profile_ids": ["control101"],
        "sequence": "A:A:A:A:B:B:B:B",
        "alpha_sequence": "A",
        "beta_sequence": "B",
    }
    write_receipts(tmp_path, [record], {"/qualified/source.py": "abc"})
    receipt = json.loads(
        (tmp_path / "candidate_receipts/balanced_001.json").read_text()
    )
    assert receipt["accepted"] is True
    assert receipt["alpha_sequence_sha256"] == hashlib.sha256(b"A").hexdigest()
    assert receipt["source_sha256"] == {"/qualified/source.py": "abc"}


def test_precursor_uses_one_alpha_beta_copy() -> None:
    """Census identity hashes canonical precursor rather than eight-chain concatenation."""
    assert (
        precursor_hash({"alpha_sequence": "ABC", "beta_sequence": "DEF"})
        == hashlib.sha256(b"ABCDEF").hexdigest()
    )
