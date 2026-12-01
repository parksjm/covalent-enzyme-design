"""Exercise actual cohort acceptance and fail closed for incompatible schemas."""

import importlib.util
import json
from pathlib import Path

import pytest

SOURCE = Path(__file__).with_name("release_nyl12_score_first_hold.py")
SPEC = importlib.util.spec_from_file_location("score_gate", SOURCE)
assert SPEC is not None and SPEC.loader is not None
GATE = importlib.util.module_from_spec(SPEC)
SPEC.loader.exec_module(GATE)
SCORES = GATE.ROOT / "analysis/nyl12_local_ligand_scores_20261130/cohort90_results01"


def test_actual_native_cohort() -> None:
    """All actual completed cohort provenance must pass the schema adapter."""
    GATE.verify_cohort(SCORES)


@pytest.mark.parametrize(
    "field,value",
    [
        ("accepted_native_cases", 89),
        ("software_acceptance", False),
        ("protocol", "wrong"),
    ],
)
def test_reject_bad_acceptance(tmp_path: Path, field: str, value: object) -> None:
    """Reject incorrect counts, failed acceptance and changed score methods."""
    accepted = json.loads((SCORES / "acceptance.json").read_text())
    accepted[field] = value
    (tmp_path / "acceptance.json").write_text(json.dumps(accepted))
    with pytest.raises(AssertionError):
        GATE.verify_cohort(tmp_path)


def test_legacy_schema_fails(tmp_path: Path) -> None:
    """Never silently substitute best10 acceptance fields for cohort fields."""
    (tmp_path / "acceptance.json").write_text(
        '{"software_acceptance": true, "cases": 90}'
    )
    with pytest.raises(KeyError):
        GATE.verify_cohort(tmp_path)
