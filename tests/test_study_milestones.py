"""Verify deterministic milestone reporting against explicit native evidence."""

from __future__ import annotations

from datetime import datetime, timedelta, timezone
import hashlib
import json
import os
from pathlib import Path
from typing import Any

import pytest


from nyl12_covalent.study_milestones import build_snapshot, render_markdown

NOW = datetime(2026, 12, 1, 12, tzinfo=timezone.utc)


def test_failure_list_inequality() -> None:
    """Native failure lists alert on content without truthiness/type coercion."""
    from nyl12_covalent.study_milestones import _matches

    rule = {"operator": "ne", "value": []}
    assert not _matches([], rule)
    assert _matches([{"stage": "failed"}], rule)
    with pytest.raises(ValueError, match="matching types"):
        _matches(True, rule)


def _rule(key: str, value: Any, operator: str = "eq") -> dict[str, Any]:
    return {"key": key, "operator": operator, "value": value}


def _item(path: Path, identity: str = "relay") -> dict[str, Any]:
    return {
        "id": identity,
        "path": str(path),
        "on_missing": "waiting",
        "fields": ["status", "counts.accepted"],
        "error_if": [_rule("status", "failed")],
        "complete_if": [_rule("counts.accepted", 10, "ge")],
        "event": "question",
        "message": "Review common checkpoint before extending sampling.",
    }


def _plan(item: dict[str, Any], kind: str = "milestones") -> dict[str, Any]:
    result: dict[str, Any] = {
        "schema_version": 1,
        "observations": [],
        "milestones": [],
    }
    result[kind] = [item]
    return result


def _evidence(tmp_path: Path, count: Any = 10, status: str = "running") -> Path:
    path = tmp_path / "native.json"
    path.write_text(json.dumps({"status": status, "counts": {"accepted": count}}))
    os.utime(path, (NOW.timestamp(), NOW.timestamp()))
    return path


def test_complete_checkpoint_preserves_native_bytes_and_records_hash(
    tmp_path: Path,
) -> None:
    path = _evidence(tmp_path)
    original = path.read_bytes()
    before = path.stat()
    snapshot = build_snapshot(_plan(_item(path)), NOW)
    milestone = snapshot["milestones"][0]
    assert milestone["state"] == "complete"
    assert milestone["values"] == {"status": "running", "counts.accepted": 10}
    assert milestone["sha256"] == hashlib.sha256(original).hexdigest()
    assert snapshot["events"] == [
        {
            "id": "relay:complete",
            "event": "question",
            "message": "Review common checkpoint before extending sampling.",
        }
    ]
    assert snapshot["scientific_jobs_changed"] is False
    assert snapshot["llm_calls"] == 0
    assert path.read_bytes() == original
    assert path.stat().st_mtime_ns == before.st_mtime_ns


def test_incomplete_gate_waits_without_completion_event(tmp_path: Path) -> None:
    snapshot = build_snapshot(_plan(_item(_evidence(tmp_path, count=9))), NOW)
    assert snapshot["milestones"][0]["state"] == "waiting"
    assert snapshot["events"] == []


@pytest.mark.parametrize("count", [0, 10])
def test_error_cannot_become_waiting_or_complete(tmp_path: Path, count: int) -> None:
    snapshot = build_snapshot(
        _plan(_item(_evidence(tmp_path, count=count, status="failed"))), NOW
    )
    assert snapshot["milestones"][0]["state"] == "error"
    assert [event["id"] for event in snapshot["events"]] == ["relay:error"]


@pytest.mark.parametrize("count", [0, 10])
def test_stale_heartbeat_cannot_become_waiting_or_complete(
    tmp_path: Path, count: int
) -> None:
    path = _evidence(tmp_path, count=count)
    old = (NOW - timedelta(hours=3)).timestamp()
    os.utime(path, (old, old))
    item = _item(path)
    item["max_age_hours"] = 2
    snapshot = build_snapshot(_plan(item), NOW)
    assert snapshot["milestones"][0]["state"] == "stale"
    assert snapshot["events"][0]["event"] == "error"
    assert snapshot["events"][0]["id"] == "relay:stale"


def test_fresh_observation_at_age_boundary_remains_observed(tmp_path: Path) -> None:
    path = _evidence(tmp_path)
    boundary = (NOW - timedelta(hours=2)).timestamp()
    os.utime(path, (boundary, boundary))
    item = _item(path)
    item["max_age_hours"] = 2
    snapshot = build_snapshot(_plan(item, "observations"), NOW)
    assert snapshot["observations"][0]["state"] == "observed"
    assert snapshot["milestones"] == []
    assert snapshot["events"] == []


@pytest.mark.parametrize("kind", ["observations", "milestones"])
def test_future_missing_artifact_waits_without_fabricated_values(
    tmp_path: Path, kind: str
) -> None:
    snapshot = build_snapshot(_plan(_item(tmp_path / "future.json"), kind), NOW)
    assert snapshot[kind][0]["state"] == "waiting"
    assert "values" not in snapshot[kind][0]
    assert "sha256" not in snapshot[kind][0]
    assert snapshot["events"] == []


def test_required_missing_artifact_raises(tmp_path: Path) -> None:
    item = _item(tmp_path / "required.json")
    item["on_missing"] = "error"
    with pytest.raises(FileNotFoundError):
        build_snapshot(_plan(item), NOW)


@pytest.mark.parametrize("value, expected", [(True, 1), (1, True), (1.0, 1)])
def test_equality_does_not_coerce_types(
    tmp_path: Path, value: Any, expected: Any
) -> None:
    item = _item(_evidence(tmp_path, count=value))
    item["complete_if"] = [_rule("counts.accepted", expected)]
    snapshot = build_snapshot(_plan(item), NOW)
    assert snapshot["milestones"][0]["state"] == "waiting"


@pytest.mark.parametrize("value, expected", [(True, 1), (1, True), ("10", 1)])
def test_numeric_gate_rejects_bool_or_text(
    tmp_path: Path, value: Any, expected: Any
) -> None:
    item = _item(_evidence(tmp_path, count=value))
    item["complete_if"] = [_rule("counts.accepted", expected, "ge")]
    with pytest.raises(ValueError, match="[Nn]umeric"):
        build_snapshot(_plan(item), NOW)


@pytest.mark.parametrize("value, expected_state", [(10, "complete"), (True, "waiting")])
def test_membership_uses_explicit_allowed_values_without_bool_coercion(
    tmp_path: Path, value: Any, expected_state: str
) -> None:
    item = _item(_evidence(tmp_path, count=value))
    item["complete_if"] = [_rule("counts.accepted", [9, 10], "in")]
    assert build_snapshot(_plan(item), NOW)["milestones"][0]["state"] == expected_state


def test_unknown_operator_fails_explicitly(tmp_path: Path) -> None:
    item = _item(_evidence(tmp_path))
    item["complete_if"] = [_rule("counts.accepted", 10, "approximately")]
    with pytest.raises(ValueError, match="[Oo]perator"):
        build_snapshot(_plan(item), NOW)


@pytest.mark.parametrize("field", ["missing", "counts.missing", "status.child"])
def test_missing_declared_evidence_field_fails(tmp_path: Path, field: str) -> None:
    item = _item(_evidence(tmp_path))
    item["fields"].append(field)
    with pytest.raises(ValueError, match="Missing declared evidence field"):
        build_snapshot(_plan(item), NOW)


@pytest.mark.parametrize("key", ["fields", "error_if", "complete_if", "path", "id"])
def test_missing_required_plan_field_fails(tmp_path: Path, key: str) -> None:
    item = _item(_evidence(tmp_path))
    del item[key]
    with pytest.raises((KeyError, ValueError)):
        build_snapshot(_plan(item), NOW)


def test_malformed_json_is_not_reported_as_waiting(tmp_path: Path) -> None:
    path = tmp_path / "broken.json"
    path.write_text('{"status":')
    with pytest.raises(json.JSONDecodeError):
        build_snapshot(_plan(_item(path)), NOW)


def test_duplicate_ids_across_observations_and_milestones_fail(tmp_path: Path) -> None:
    item = _item(_evidence(tmp_path))
    plan = _plan(item)
    plan["observations"] = [dict(item)]
    with pytest.raises(ValueError, match="unique"):
        build_snapshot(plan, NOW)


@pytest.mark.parametrize("version", [0, 2, "1"])
def test_unsupported_schema_version_fails(tmp_path: Path, version: Any) -> None:
    plan = _plan(_item(_evidence(tmp_path)))
    plan["schema_version"] = version
    with pytest.raises(ValueError):
        build_snapshot(plan, NOW)


def test_naive_observation_time_fails(tmp_path: Path) -> None:
    with pytest.raises(ValueError, match="timezone"):
        build_snapshot(_plan(_item(_evidence(tmp_path))), NOW.replace(tzinfo=None))


def test_local_time_is_rendered_in_utc_and_events_remain_repeatable(
    tmp_path: Path,
) -> None:
    plan = _plan(_item(_evidence(tmp_path)))
    local = NOW.astimezone(timezone(timedelta(hours=-5)))
    first = build_snapshot(plan, local)
    assert first == build_snapshot(plan, NOW)
    assert first["observed_utc"] == "2026-12-01T12:00:00+00:00"
    markdown = render_markdown(first)
    assert "| relay | complete |" in markdown
    assert "relay:complete: Review common checkpoint" in markdown
    assert "No scientific jobs changed; no LLM calls." in markdown
    assert markdown.endswith("\n")


def test_markdown_identifies_pending_native_artifact(tmp_path: Path) -> None:
    snapshot = build_snapshot(_plan(_item(tmp_path / "future.json")), NOW)
    assert "| relay | waiting | Pending declared artifact |" in render_markdown(
        snapshot
    )
