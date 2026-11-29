"""Read explicit scientific evidence into small, deterministic decision cards."""

from __future__ import annotations

from datetime import datetime, timezone
import hashlib
import json
from pathlib import Path
import re
from typing import Any


def _field(record: dict[str, Any], key: str) -> Any:
    value: Any = record
    for part in key.split("."):
        if not isinstance(value, dict) or part not in value:
            raise ValueError(f"Missing declared evidence field: {key}")
        value = value[part]
    return value


def _matches(value: Any, rule: dict[str, Any]) -> bool:
    expected = rule["value"]
    operator = rule["operator"]
    if operator == "eq":
        return type(value) is type(expected) and value == expected
    if operator == "ne":
        if type(value) is not type(expected):
            raise ValueError("Inequality evidence requires matching types")
        return value != expected
    if operator == "ge":
        if type(value) not in (int, float) or type(expected) not in (int, float):
            raise ValueError("Numeric evidence comparison requires numbers")
        return value >= expected
    if operator == "in":
        if not isinstance(expected, list):
            raise ValueError("Membership evidence requires an explicit list")
        return any(type(value) is type(item) and value == item for item in expected)
    raise ValueError(f"Unsupported evidence operator: {operator}")


def build_snapshot(plan: dict[str, Any], now: datetime) -> dict[str, Any]:
    """Summarize declared observations and milestones without executing science.

    Args:
        plan: Versioned plan with observations, milestones and explicit paths.
        now: Timezone-aware observation time.

    Returns:
        Source-bound observations, milestone states and deduplicatable events.

    Raises:
        ValueError: If evidence or a declared plan contract is malformed.
    """
    if plan["schema_version"] != 1 or now.tzinfo is None:
        raise ValueError("Require schema1 and timezone-aware time")
    observations, milestones, events = [], [], []
    ids: set[str] = set()
    for kind in ("observations", "milestones"):
        for item in plan[kind]:
            identity = item["id"]
            if not isinstance(identity, str) or not re.fullmatch(
                r"[a-z][a-z0-9_]*", identity
            ):
                raise ValueError("Evidence IDs must be descriptive safe identifiers")
            if identity in ids:
                raise ValueError("Evidence IDs must be unique")
            ids.add(identity)
            path = Path(item["path"])
            result: dict[str, Any] = dict(id=identity, path=str(path))
            if not path.is_file():
                if item["on_missing"] != "waiting":
                    raise FileNotFoundError(path)
                result["state"] = "waiting"
                (observations if kind == "observations" else milestones).append(result)
                continue
            raw = path.read_bytes()
            record = json.loads(raw)
            result["sha256"] = hashlib.sha256(raw).hexdigest()
            result["values"] = {key: _field(record, key) for key in item["fields"]}
            result["state"] = "observed"
            if "max_age_hours" in item:
                age = (now.timestamp() - path.stat().st_mtime) / 3600
                if age > item["max_age_hours"]:
                    result["state"] = "stale"
                    events.append(
                        dict(
                            id=identity + ":stale",
                            event="error",
                            message=f"Stale evidence: {path}",
                        )
                    )
            for rule in item["error_if"]:
                if _matches(_field(record, rule["key"]), rule):
                    result["state"] = "error"
                    events.append(
                        dict(
                            id=identity + ":error",
                            event="error",
                            message=f"Failed evidence: {path}",
                        )
                    )
            if kind == "milestones":
                passed = all(
                    _matches(_field(record, rule["key"]), rule)
                    for rule in item["complete_if"]
                )
                if not item["complete_if"]:
                    raise ValueError("Milestone completion needs explicit acceptance")
                if not passed and result["state"] == "observed":
                    result["state"] = "waiting"
                elif result["state"] == "observed":
                    result["state"] = "complete"
                    events.append(
                        dict(
                            id=identity + ":complete",
                            event=item["event"],
                            message=item["message"],
                        )
                    )
                milestones.append(result)
            else:
                observations.append(result)
    return dict(
        observed_utc=now.astimezone(timezone.utc).isoformat(),
        observations=observations,
        milestones=milestones,
        events=events,
        scientific_jobs_changed=False,
        llm_calls=0,
    )


def render_markdown(snapshot: dict[str, Any]) -> str:
    """Render a compact status note preserving the evidence/acceptance distinction.

    Args:
        snapshot: Output from build_snapshot.

    Returns:
        Markdown suitable for a bounded human or GPT milestone review.
    """
    lines = [
        "# Nyl12 deterministic checkpoint",
        "",
        f"Observed UTC: {snapshot['observed_utc']}",
        "",
        "No scientific jobs changed; no LLM calls.",
        "",
        "| Item | State | Selected evidence |",
        "| --- | --- | --- |",
    ]
    for item in snapshot["observations"] + snapshot["milestones"]:
        values = (
            json.dumps(item["values"], ensure_ascii=False)
            if "values" in item
            else "Pending declared artifact"
        )
        lines.append(f"| {item['id']} | {item['state']} | {values} |")
    lines.extend(["", "Decisions/events:"])
    for event in snapshot["events"]:
        lines.append(f"- {event['id']}: {event['message']}")
    return "\n".join(lines) + "\n"
