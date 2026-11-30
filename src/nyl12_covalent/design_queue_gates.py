"""Explicit finite dependency and scientific gates for staged native cohorts."""

from __future__ import annotations

from datetime import datetime, timezone
import math
from typing import Any

from .design_native_status import COMPARISON_GATES


def prior_controller_ready(
    terminal: dict[str, Any] | None,
    job: dict[str, Any],
    remaining_seconds: float,
) -> bool:
    """Require normal prior controller termination within an explicit budget.

    Args:
        terminal: Native queue terminal receipt, absent while work is ongoing.
        job: Standard launcher's actual process record, including exit status.
        remaining_seconds: Seconds remaining in the new cohort's fixed budget.

    Returns:
        Whether both valid terminal evidence and process completion are present.

    Raises:
        TimeoutError: The new cohort's fixed budget has expired.
        RuntimeError: The predecessor failed or has inconsistent terminal evidence.
        ValueError: The native queue terminated in an unqualified state.
    """
    if remaining_seconds <= 0:
        raise TimeoutError(
            "Fixed native cohort budget expired before dependency release"
        )
    exit_status = job["exit_status"]
    if exit_status is not None and exit_status != 0:
        raise RuntimeError(f"Prior native controller failed: exit={exit_status}")
    if terminal is not None and terminal["status"] not in {
        "queue_completed",
        "budget_expired",
    }:
        raise ValueError("Prior native queue has no qualified terminal state")
    if exit_status == 0 and terminal is None:
        raise RuntimeError("Prior native controller exited without terminal receipt")
    return exit_status == 0 and terminal is not None


def require_complete_comparison(payload: dict[str, Any]) -> None:
    """Require all process/science/comparison gates, preserving geometric negatives.

    Args:
        payload: Complete canary comparison acceptance record.

    Raises:
        ValueError: Any independent gate is absent or is not explicitly true.
    """
    if not all(payload.get(key) is True for key in COMPARISON_GATES):
        raise ValueError("Complete native/Amber/filter/ranking comparison required")


def activation_deadlines(activation: dict[str, Any]) -> tuple[str, str]:
    """Validate immutable20h native/24h overall compute budgets.

    Args:
        activation: First-core Amber activation with explicit Unix times.

    Returns:
        Native and overall UTC deadlines fixed once at activation.

    Raises:
        ValueError: Times are nonfinite, invalid or change the approved budgets.
    """
    fields = (
        "activated_unix",
        "native_deadline_unix",
        "overall_deadline_unix",
        "downstream_compute_deadline_unix",
    )
    if any(type(activation[k]) not in (int, float) for k in fields):
        raise ValueError("Explicit numeric activation times required")
    values = [float(activation[k]) for k in fields]
    if not all(math.isfinite(v) and v > 0 for v in values):
        raise ValueError("Finite positive activation times required")
    start, native, overall, downstream = values
    if native != start + 20 * 3600 or overall != start + 24 * 3600:
        raise ValueError("Exact fixed20h native and24h overall budgets required")
    if downstream != overall:
        raise ValueError("Downstream budget must equal fixed24h overall budget")
    return (
        datetime.fromtimestamp(native, timezone.utc).isoformat(),
        datetime.fromtimestamp(overall, timezone.utc).isoformat(),
    )
