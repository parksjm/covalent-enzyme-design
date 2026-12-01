"""Verify finite budget failures and immutable-source acceptance before native launch."""

from __future__ import annotations

from datetime import datetime, timedelta, timezone
import hashlib
import json
from pathlib import Path
import sys

import pytest

sys.path.insert(0, str(Path(__file__).resolve().parent))
import generate_balanced as generation  # noqa: E402
import run_campaign as campaign  # noqa: E402


def test_expired_budget_rejected() -> None:
    """An elapsed allocation must not renew itself or dispatch more work."""
    with pytest.raises(TimeoutError):
        campaign.require_budget(
            {
                "deadline": (
                    datetime.now(timezone.utc) - timedelta(seconds=1)
                ).isoformat()
            }
        )


def test_current_budget_accepted() -> None:
    """The current fixed allocation has positive remaining budget and free disk."""
    plan = json.loads((campaign.CAMPAIGN / "plan.json").read_text())
    assert 0 < campaign.require_budget(plan) <= 72 * 3600


def test_source_tamper_rejected(tmp_path: Path) -> None:
    """A changed native source cannot pass the qualified hash verifier."""
    path = tmp_path / "source.py"
    path.write_text("original")
    digest = hashlib.sha256(path.read_bytes()).hexdigest()
    generation.verify_hashes({str(path): digest})
    path.write_text("changed")
    with pytest.raises(ValueError, match="hash mismatch"):
        generation.verify_hashes({str(path): digest})


def test_exact_strata_and_required_gate_contract() -> None:
    """Every planned arm/parent has24draws and each complete scientific gate is explicit."""
    plan = json.loads((campaign.CAMPAIGN / "plan.json").read_text())
    assert (
        plan["raw_draw_budget"]
        == len(generation.PROFILES) * len(plan["parents"]) * 24
        == 144
    )
    assert plan["mutable_counts"] == [227, 228, 237]
    assert plan["renewable"] is False
    assert len(campaign.FIELDS) == 7
