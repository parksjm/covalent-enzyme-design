"""Preserve explicit execution states while finalizing finite budget reports."""

from __future__ import annotations

from typing import Any

from .design_pipeline_manifest import STAGES

REPORT_STAGES = {"metrics", "inspection"}
TERMINAL = {"completed", "failed", "blocked"}


def close_budget(plan: dict[str, Any], state: dict[str, Any]) -> None:
    """Close unsubmitted science stages, preserving running and accepted evidence.

    Args:
        plan: Immutable finite stage plan.
        state: Authoritative execution state updated with explicit cutoff reasons.
    """
    state["budget_exhausted"] = True
    for case in plan["cases"]:
        stages = state["cases"].setdefault(case["case_id"], {})
        for name in STAGES:
            previous = stages.get(name, {})
            if name in REPORT_STAGES or previous.get("status") in TERMINAL:
                continue
            if previous.get("status") == "submitted":
                continue
            stages[name] = {
                "status": "blocked",
                "reason": "cutoff_skipped",
                "previous_status": previous.get("status", "not_observed"),
            }


def budget_report_status(state: dict[str, Any]) -> str:
    """Return whether the bounded CPU report still needs to drain."""
    reports = [
        stages.get(name, {}).get("status")
        for stages in state["cases"].values()
        for name in REPORT_STAGES
    ]
    return (
        "budget_exhausted"
        if all(value in TERMINAL for value in reports)
        else "finalizing_budget"
    )
