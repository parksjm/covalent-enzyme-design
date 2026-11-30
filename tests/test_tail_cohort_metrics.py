"""Qualify finite profile-aware metric lineage and actual RMSD CLI binding."""

from __future__ import annotations

import importlib.util
import json
from pathlib import Path
import subprocess

import pytest

SOURCE = (
    Path(__file__).resolve().parents[1]
    / "design/nyl12_tail_pilot_20261129/downstream_source/cohort_metrics.py"
)
SPEC = importlib.util.spec_from_file_location("tail_cohort_metrics", SOURCE)
cohort = importlib.util.module_from_spec(SPEC)
SPEC.loader.exec_module(cohort)


@pytest.mark.parametrize(
    "problem", [None, "duplicate", "count", "unsafe", "lineage", "seed"]
)
def test_explicit_lineage_validation(tmp_path: Path, problem: str | None) -> None:
    """Deduplicated genotypes retain all profile and source-parent memberships."""
    rows = [
        dict(case_id="WT_seed_1", candidate="WT", seed=1),
        dict(
            case_id="tail_01_seed_1",
            candidate="tail_01",
            seed=1,
            profile_ids=["control101", "tail_only"],
            source_parents=["max", "later"],
            strata=[{"profile_id": "tail_only", "source_parent": "later"}],
            mutation_count=3,
        ),
    ]
    if problem == "duplicate":
        rows[1]["case_id"] = rows[0]["case_id"]
    elif problem == "unsafe":
        rows[1]["case_id"] = "../unsafe"
    elif problem == "lineage":
        del rows[1]["strata"]
    elif problem == "seed":
        rows[1]["seed"] = "1"
    path = tmp_path / "cohort.json"
    path.write_text(json.dumps({"cases": rows}))
    if problem:
        with pytest.raises(ValueError):
            cohort.load_cohort(path, 3 if problem == "count" else 2)
    else:
        result = cohort.load_cohort(path, 2)
        assert result["tail_01_seed_1"]["source_parents"] == ["max", "later"]
    with pytest.raises(ValueError, match="manifest"):
        cohort.load_cohort(None, 2)


def test_rmsd_calls_existing_cli_with_explicit_effective_parent_map(
    tmp_path: Path, monkeypatch: pytest.MonkeyPatch
) -> None:
    """A quarantined case cannot prevent RMSD for successful native/Amber pairs."""
    output, amber = tmp_path / "metrics", tmp_path / "amber"
    case = "tail_01_seed_1"
    base = amber / case / "amber"
    base.mkdir(parents=True)
    (output / "inspection" / case).mkdir(parents=True)
    (base / "physical_pairing.json").write_text(
        json.dumps({"physical_alpha_to_beta": dict(zip("ABCD", "FGHE", strict=True))})
    )
    (base / "canonicalization_receipt.json").write_text(
        json.dumps(
            {"actual_to_derived_beta_chain": dict(zip("FGHE", "EFGH", strict=True))}
        )
    )
    parents, mapping = tmp_path / "parents.json", tmp_path / "source_parents.json"
    parents.write_text("{}")
    mapping.write_text(json.dumps({"WT": None, "tail_01": "max"}))
    reports = [
        {"case": case, "status": "completed"},
        {"case": "WT_seed_1", "status": "failed_process"},
    ]
    calls = []

    def run(command: list[str], **kwargs: object) -> subprocess.CompletedProcess:
        calls.append(command)
        return subprocess.CompletedProcess(command, 0)

    monkeypatch.setattr(cohort.subprocess, "run", run)
    result = cohort.collect_rmsd(tmp_path, output, amber, reports, parents, mapping)
    assert result["model_count"] == 1
    assert calls[0][-2:] == ["--expected-models", "1"]
    assert json.loads((output / "completed_source_parents.json").read_text()) == {
        "tail_01": "max"
    }
    assert (
        json.loads(
            (output / "inspection" / case / "physical_pairing.json").read_text()
        )["physical_pairs_verified"]
        is True
    )
    assert (
        cohort.collect_rmsd(tmp_path, output, amber, [], parents, mapping)[
            "model_count"
        ]
        == 0
    )
    with pytest.raises(ValueError, match="Explicit parent"):
        cohort.collect_rmsd(tmp_path, output, amber, [], None, mapping)
