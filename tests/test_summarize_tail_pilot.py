"""Exercise explicit pending/error states and sequence-free aggregation."""

import importlib.util
import json
from pathlib import Path

import pytest

SPEC = importlib.util.spec_from_file_location(
    "tail_summary",
    Path(__file__).resolve().parents[1] / "scripts/summarize_tail_pilot.py",
)
assert SPEC and SPEC.loader
MODULE = importlib.util.module_from_spec(SPEC)
SPEC.loader.exec_module(MODULE)


def write(path: Path, value: object) -> None:
    path.parent.mkdir(parents=True, exist_ok=True)
    path.write_text(json.dumps(value))


@pytest.fixture
def campaign(tmp_path: Path) -> Path:
    case = dict(identity="WT_seed_1", candidate="WT", seed=1)
    for key in ("native_prediction", "assessment"):
        case[key] = str(tmp_path / f"{key}.json")
    write(
        tmp_path / "upstream/cohort_release02.json",
        dict(
            cases=[case], run=str(tmp_path / "upstream/run"), prediction_cutoff="cutoff"
        ),
    )
    write(
        tmp_path / "downstream/release02/cohort_metadata.json",
        dict(
            cases=[
                dict(
                    case_id="WT_seed_1",
                    profile_ids=[],
                    alpha_sequence="SECRET_SEQUENCE",
                )
            ]
        ),
    )
    return tmp_path


def test_pending_is_explicit_and_private(campaign: Path) -> None:
    result = MODULE.summarize(campaign)
    assert result["totals"]["native_pending"] == 1
    assert result["totals"]["Amber_pending"] == 1
    assert result["upstream_job"]["artifact_missing"]
    assert "SECRET_SEQUENCE" not in json.dumps(result)
    assert "alpha_sequence" not in json.dumps(result)


@pytest.mark.parametrize("exit_status", [0, 1])
def test_process_outcome_is_separate_from_qc(campaign: Path, exit_status: int) -> None:
    write(
        campaign / "native_prediction.json",
        dict(candidate="WT", actual_seed=1, exit_status=exit_status),
    )
    write(
        campaign / "assessment.json",
        dict(
            candidate="WT",
            actual_seed=1,
            physically_accepted=exit_status == 0,
            positive_phi_AB_assigned=3 if exit_status == 0 else 0,
        ),
    )
    write(
        campaign / "downstream/release03/state/state.json",
        dict(
            status="waiting",
            cases={
                "WT_seed_1": {
                    "prediction": {
                        "status": "completed" if exit_status == 0 else "failed"
                    }
                }
            },
        ),
    )
    result = MODULE.summarize(campaign)
    assert result["totals"]["native_completed"] == int(exit_status == 0)
    assert result["totals"]["native_failed"] == int(exit_status != 0)
    assert result["totals"]["native_qc_pass"] == int(exit_status == 0)
    assert result["totals"]["positive_AB_sites"] == (3 if exit_status == 0 else 0)


def test_amber_completion_and_force_are_separate(campaign: Path) -> None:
    write(
        campaign / "downstream/release02/amber/WT_seed_1/scientific_acceptance.json",
        dict(force_converged=False, chemical_after_accepted=True),
    )
    counts = MODULE.summarize(campaign)["by_arm"]["WT"]
    assert counts["Amber_completed"] == 1
    assert counts["Amber_force_converged"] == 0
    assert counts["Amber_chemical_accepted"] == 1


def test_invalid_json_raises(campaign: Path) -> None:
    (campaign / "assessment.json").write_text("invalid")
    with pytest.raises(json.JSONDecodeError):
        MODULE.summarize(campaign)


def test_unknown_state_case_raises(campaign: Path) -> None:
    write(campaign / "downstream/release03/state/state.json", dict(cases={"other": {}}))
    with pytest.raises(ValueError, match="source cases"):
        MODULE.summarize(campaign)


def test_receipt_identity_mismatch_raises(campaign: Path) -> None:
    write(campaign / "assessment.json", dict(candidate="OTHER", actual_seed=1))
    with pytest.raises(ValueError, match="identity"):
        MODULE.summarize(campaign)


def test_cli_writes_identical_public_json(
    campaign: Path,
    tmp_path: Path,
    monkeypatch: pytest.MonkeyPatch,
    capsys: pytest.CaptureFixture[str],
) -> None:
    output = tmp_path / "public.json"
    monkeypatch.setattr(
        "sys.argv", ["summary", "--campaign", str(campaign), "--output", str(output)]
    )
    MODULE.main()
    assert json.loads(capsys.readouterr().out) == json.loads(output.read_text())
    assert (
        MODULE.summarize(campaign)["stage_counts"]["amber"]["pending_unobserved"] == 1
    )


def test_nonobject_json_raises(tmp_path: Path) -> None:
    path = tmp_path / "array.json"
    write(path, [])
    with pytest.raises(ValueError, match="JSON object"):
        MODULE.read_object(path)


def test_duplicate_source_cases_raise(campaign: Path) -> None:
    path = campaign / "upstream/cohort_release02.json"
    value = json.loads(path.read_text())
    value["cases"] *= 2
    write(path, value)
    with pytest.raises(ValueError, match="Duplicate cases"):
        MODULE.summarize(campaign)


def test_rejected_native_pose_has_no_assigned_site_count(campaign: Path) -> None:
    """Actual rejected native assessments record a null accepted-pose assignment."""
    write(
        campaign / "assessment.json",
        dict(
            candidate="WT",
            actual_seed=1,
            physically_accepted=False,
            positive_phi_AB_assigned=None,
        ),
    )
    result = MODULE.summarize(campaign)
    assert result["totals"]["native_qc_reject"] == 1
    assert result["totals"]["positive_AB_sites"] == 0
