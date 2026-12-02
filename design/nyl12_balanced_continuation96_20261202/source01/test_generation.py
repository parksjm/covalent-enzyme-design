"""Verify native-output adoption, historical deduplication and receipt writing."""

from datetime import datetime, timedelta, timezone
import hashlib
import json
from pathlib import Path
import subprocess
import sys

import pytest

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
import generate_continuation as generation  # noqa: E402


@pytest.mark.parametrize("overlap", [False, True])
def test_full_native_output_audit_and_historical_dedup(
    tmp_path: Path, monkeypatch: pytest.MonkeyPatch, overlap: bool
) -> None:
    """Actual qualified native FASTAs pass audits, with historical repeats rejected."""
    previous = HERE.parents[1] / "nyl12_balanced_expansion_20261201"
    original_fasta = generation._fasta
    ranking = json.loads((HERE.parent / "dedup_ranking.json").read_text())
    if not overlap:
        ranking = {
            "ranked": [
                {"sequence_sha256": hashlib.sha256(f"fixture_{i}".encode()).hexdigest()}
                for i in range(216)
            ],
            "rejections": [],
        }
    rank_path = tmp_path / "ranking.json"
    rank_path.write_text(json.dumps(ranking))
    inventory = tmp_path / "inventory.json"
    inventory.write_text(json.dumps({"observations": []}))
    (tmp_path / "plan.json").write_text(
        json.dumps(
            {
                "source_sha256": {
                    str(HERE / "generate_continuation.py"): hashlib.sha256(
                        (HERE / "generate_continuation.py").read_bytes()
                    ).hexdigest()
                },
                "deadline": (
                    datetime.now(timezone.utc) + timedelta(hours=1)
                ).isoformat(),
                "dedup_ranking": str(rank_path),
                "dedup_inventory": str(inventory),
            }
        )
    )
    monkeypatch.setattr(generation, "CAMPAIGN", tmp_path)
    monkeypatch.setattr(generation, "journal", lambda *args: None)
    monkeypatch.setattr(
        generation,
        "_fasta",
        lambda p: original_fasta(
            previous / "generation" / p.relative_to(tmp_path / "generation")
        )[:17],
    )
    calls = []

    def native_run(argv: list[str], **kwargs: object) -> subprocess.CompletedProcess:
        calls.append(argv)
        return subprocess.CompletedProcess(
            argv, 0, stdout='{"accepted":true}', stderr=""
        )

    monkeypatch.setattr(generation.subprocess, "run", native_run)
    if overlap:
        with pytest.raises(ValueError, match="overlapspriorqualifiedinventory"):
            generation.main()
        assert not (tmp_path / "generation/scientific_acceptance.json").exists()
        return
    generation.main()
    receipt = json.loads(
        (tmp_path / "generation/scientific_acceptance.json").read_text()
    )
    assert receipt["accepted"] is True and receipt["unique_count"] == 96
    assert receipt["overlap_prior_sequences"] == []
    assert len(list((tmp_path / "generation/candidate_receipts").glob("*.json"))) == 96
    assert len(calls) == 7
    assert all(
        argv[argv.index("--number_of_batches") + 1] == "16" for argv in calls[1:]
    )
