"""Focused tests for bounded local Nyl12 status rendering."""

import json
from pathlib import Path

import pytest

from scripts.nyl12_status_summary import (
    DIRECT_COMPLETE,
    DIRECT_STATE,
    HYDRATION,
    RANKING_312,
    RANKING_STATE,
    US_CORRECTIVE,
    US_HANDOFF,
    StatusDataError,
    render_status,
)


def _write(root: Path, relative_path: Path, value: object) -> None:
    path = root / relative_path
    path.parent.mkdir(parents=True, exist_ok=True)
    path.write_text(json.dumps(value), encoding="utf-8")


def _sources(root: Path) -> None:
    _write(root, DIRECT_COMPLETE, {"horizon_ps": 65, "sampling_converged": False})
    _write(
        root,
        DIRECT_STATE,
        {
            "observed_utc": "2026-12-02T23:02:00Z",
            "phase": "waiting",
            "next_horizon_ps": 70,
            "completed": [60, 65],
        },
    )
    _write(
        root,
        RANKING_STATE,
        {
            "last_checked_utc": "2026-12-02T22:59:00Z",
            "last_complete_utc": "2026-12-02T22:58:00Z",
            "process_state": "running",
            "counts": {
                "total_design_sequences": 216,
                "complete_paired_designs": 185,
                "ranked_pose_recovered": 37,
            },
            "scientific_acceptance": "structural_triage_only",
        },
    )
    _write(
        root,
        RANKING_312,
        {
            "last_checked_utc": "2026-12-02T23:05:00Z",
            "last_complete_utc": "2026-12-02T23:04:00Z",
            "process_state": "running",
            "counts": {"total_design_sequences": 312, "complete_paired_designs": 186},
            "scientific_acceptance": "structural_triage_only",
        },
    )
    _write(
        root,
        US_CORRECTIVE,
        {
            "observed_utc": "2026-12-02T23:03:00Z",
            "host": "azalea",
            "phase": "three_native_ramps_running",
            "production": "conditional_not_yet_started",
        },
    )
    _write(
        root,
        US_HANDOFF,
        {
            "observed_utc": "2026-12-02T23:03:00Z",
            "histories": {"OG": {}, "Nleave": {}, "Nalpha": {}},
            "engines": [{}, {}, {}],
            "pooling_authorized": False,
        },
    )
    _write(
        root,
        HYDRATION,
        {
            "observed_utc": "2026-12-02T22:54:00Z",
            "all_waters_MM": True,
            "sampling_converged": False,
            "replicas": {
                name: {"accepted_ps": duration}
                for name, duration in zip(
                    (
                        "retained_seed01",
                        "retained_seed02",
                        "removed_seed01",
                        "removed_seed02",
                    ),
                    (20, 20, 25, 25),
                    strict=True,
                )
            },
        },
    )


def test_render_status_labels_observation_times_and_bounded_fields(
    tmp_path: Path,
) -> None:
    _sources(tmp_path)

    result = render_status(tmp_path)

    assert "not live-polled" in result
    assert "observed 2026-12-02T23:02:00Z" in result
    assert "Ranking checked 2026-12-02T22:59:00Z" in result
    assert "US corrective snapshot observed 2026-12-02T23:03:00Z" in result
    assert "Ranking 312 checked 2026-12-02T23:05:00Z" in result
    assert "Hydration cached assessment observed 2026-12-02T22:54:00Z" in result
    assert "total_design_sequences" not in result
    assert "process.command" not in result
    assert len(result.splitlines()) <= 20


def test_missing_required_source_fails_clearly(tmp_path: Path) -> None:
    _sources(tmp_path)
    (tmp_path / US_CORRECTIVE).unlink()

    with pytest.raises(StatusDataError, match="Required status source is missing"):
        render_status(tmp_path)


def test_malformed_json_fails_clearly(tmp_path: Path) -> None:
    _sources(tmp_path)
    (tmp_path / RANKING_STATE).write_text("{broken", encoding="utf-8")

    with pytest.raises(StatusDataError, match="Invalid JSON"):
        render_status(tmp_path)


def test_missing_required_field_fails_instead_of_using_fallback(tmp_path: Path) -> None:
    _sources(tmp_path)
    _write(tmp_path, DIRECT_STATE, {"phase": "waiting"})

    with pytest.raises(StatusDataError, match="Required field 'completed' is missing"):
        render_status(tmp_path)
