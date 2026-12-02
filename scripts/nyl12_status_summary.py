"""Render a compact summary from local Nyl12 checkpoint JSON files."""

from __future__ import annotations

import json
import logging
from pathlib import Path
from typing import Any

LOGGER = logging.getLogger(__name__)
ROOT = Path(__file__).resolve().parents[1]
DIRECT_COMPLETE = Path(
    "analysis/direct_auto_checkpoints_20261202/run01/latest_complete.json"
)
DIRECT_STATE = Path("analysis/direct_auto_checkpoints_20261202/run01/state.json")
RANKING_STATE = Path(
    "analysis/paired_design_ranking_20261202/follower_release01/state.json"
)
RANKING_312 = Path(
    "analysis/paired_design_ranking_312_20261202/follower_release01/state.json"
)
US_CORRECTIVE = Path(
    "analysis/evening_us_checkpoint_20261202/latest_corrective_sampling.json"
)
US_HANDOFF = Path("analysis/evening_us_checkpoint_20261202/actual_peak10_handoff.json")
HYDRATION = Path("analysis/evening_hydration_checkpoint_20261202/assessment.json")
REPLICAS = ("retained_seed01", "retained_seed02", "removed_seed01", "removed_seed02")


class StatusDataError(ValueError):
    """Raised when a required status source or field is unavailable."""


def _load(root: Path, path: Path) -> dict[str, Any]:
    try:
        value = json.loads((root / path).read_text(encoding="utf-8"))
    except FileNotFoundError as exc:
        raise StatusDataError(f"Required status source is missing: {path}") from exc
    except json.JSONDecodeError as exc:
        raise StatusDataError(f"Invalid JSON in status source {path}: {exc}") from exc
    if not isinstance(value, dict):
        raise StatusDataError(f"Status source must be a JSON object: {path}")
    return value


def _need(source: dict[str, Any], key: str, label: str) -> Any:
    if key not in source:
        raise StatusDataError(f"Required field {key!r} is missing from {label}")
    return source[key]


def _obj(source: dict[str, Any], key: str, label: str) -> dict[str, Any]:
    value = _need(source, key, label)
    if not isinstance(value, dict):
        raise StatusDataError(f"Field {key!r} in {label} must be a JSON object")
    return value


def render_status(root: Path = ROOT) -> str:
    """Render last-observed state and explicitly dated cached audits.

    Args:
        root: Repository root containing the required native JSON sources.

    Returns:
        A concise summary with observation times and allowlisted scalar fields.

    Raises:
        StatusDataError: If a required source or field is missing or malformed.
    """
    dc, ds = _load(root, DIRECT_COMPLETE), _load(root, DIRECT_STATE)
    ranking, ranking_312, us, handoff, hydration = (
        _load(root, p)
        for p in (RANKING_STATE, RANKING_312, US_CORRECTIVE, US_HANDOFF, HYDRATION)
    )
    counts = _obj(ranking, "counts", str(RANKING_STATE))
    counts_312 = _obj(ranking_312, "counts", str(RANKING_312))
    histories = _obj(handoff, "histories", str(US_HANDOFF))
    replicas = _obj(hydration, "replicas", str(HYDRATION))
    completed = _need(ds, "completed", str(DIRECT_STATE))
    if not isinstance(completed, list):
        raise StatusDataError("Direct completed horizons must be a JSON array")
    accepted = [
        f"{name}={_need(_obj(replicas, name, str(HYDRATION)), 'accepted_ps', str(HYDRATION))} ps"
        for name in REPLICAS
    ]
    direct_time = _need(ds, "observed_utc", str(DIRECT_STATE))
    rank_time = _need(ranking, "last_checked_utc", str(RANKING_STATE))
    rank_312_time = _need(ranking_312, "last_checked_utc", str(RANKING_312))
    us_time = _need(us, "observed_utc", str(US_CORRECTIVE))
    hydration_time = _need(hydration, "observed_utc", str(HYDRATION))
    lines = [
        "Nyl12 status: local files only; state is last observed, not live-polled.",
        f"Direct observed {direct_time}: {_need(ds, 'phase', str(DIRECT_STATE))}; next {_need(ds, 'next_horizon_ps', str(DIRECT_STATE))} ps.",
        f"Direct accepted: {_need(dc, 'horizon_ps', str(DIRECT_COMPLETE))} ps; converged={_need(dc, 'sampling_converged', str(DIRECT_COMPLETE))}; completed={','.join(map(str, completed))} ps.",
        f"Ranking checked {rank_time}: reported {_need(ranking, 'process_state', str(RANKING_STATE))}; universe {_need(counts, 'total_design_sequences', str(RANKING_STATE))} sequences.",
        f"Ranking result {_need(ranking, 'last_complete_utc', str(RANKING_STATE))}: {_need(counts, 'complete_paired_designs', str(RANKING_STATE))} complete; {_need(counts, 'ranked_pose_recovered', str(RANKING_STATE))} poses recovered; {_need(ranking, 'scientific_acceptance', str(RANKING_STATE))}.",
        f"Ranking 312 checked {rank_312_time}: reported {_need(ranking_312, 'process_state', str(RANKING_312))}; {_need(counts_312, 'total_design_sequences', str(RANKING_312))} sequences, {_need(counts_312, 'complete_paired_designs', str(RANKING_312))} complete; {_need(ranking_312, 'scientific_acceptance', str(RANKING_312))}.",
        f"US corrective snapshot observed {us_time}: host={_need(us, 'host', str(US_CORRECTIVE))}; phase={_need(us, 'phase', str(US_CORRECTIVE))}; production={_need(us, 'production', str(US_CORRECTIVE))}.",
        f"US handoff observed {_need(handoff, 'observed_utc', str(US_HANDOFF))}: histories={','.join(histories)}; engines={len(_need(handoff, 'engines', str(US_HANDOFF)))}; pooling={_need(handoff, 'pooling_authorized', str(US_HANDOFF))}.",
        f"Hydration cached assessment observed {hydration_time}: all_waters_MM={_need(hydration, 'all_waters_MM', str(HYDRATION))}; converged={_need(hydration, 'sampling_converged', str(HYDRATION))}.",
        "Hydration accepted: " + ", ".join(accepted) + ".",
    ]
    return "\n".join(lines)


def main() -> int:
    """Print the summary or report invalid source data to stderr."""
    logging.basicConfig(level=logging.ERROR, format="%(levelname)s: %(message)s")
    try:
        print(render_status())
    except StatusDataError as exc:
        LOGGER.error("Cannot render Nyl12 status: %s", exc)
        return 2
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
