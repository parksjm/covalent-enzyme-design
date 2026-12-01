"""Exercise real canonical exports and fail-closed publication gates."""

from __future__ import annotations

import copy
import csv
from pathlib import Path

import pytest

from nyl12_covalent.design_inspection import load, publish, qualify, validate_pdb

ROOT = Path(__file__).resolve().parents[1]
RANK = ROOT / "analysis/nyl12_design_ranking_20261130/run04/ranking_authoritative.json"
REPORT = (
    ROOT
    / "design/nyl12_tail_pilot_20261129/downstream/release04/metrics/final_full_metrics.json"
)


@pytest.fixture
def real_case() -> tuple[dict, dict]:
    """Return accepted immutable WT evidence from the existing qualified run."""
    rank, report = load(RANK), load(REPORT)
    case = copy.deepcopy(rank["cases"][0])
    amber = next(a for a in report["Amber"] if a["case"] == case["case"])
    return case, copy.deepcopy(amber)


def test_real_canonical_export(real_case: tuple[dict, dict]) -> None:
    """Actual qualified canonical coordinates retain four registered A sites."""
    case, amber = real_case
    result = qualify(case, amber, 1)
    assert result["AAAA_view"] and result["A_sites"] == 4
    assert result["confidence_filter_status"] == "uncalibrated_review_required"


@pytest.mark.parametrize(
    "failure",
    [
        "confidence",
        "negative_phi",
        "pdb",
        "identity",
        "sites",
        "force",
        "mapping",
        "sha",
        "receipt",
    ],
)
def test_reject_invalid_evidence(real_case: tuple[dict, dict], failure: str) -> None:
    """Missing confidence, mapping, geometry and source identity fail explicitly."""
    case, amber = real_case
    if failure == "confidence":
        del case["native_contact5_I_score_12"]
    elif failure == "negative_phi":
        next(s for s in case["sites"] if s["stage"] == "Amber_relaxed")[
            "herschlag_phi"
        ] = -80
    elif failure == "pdb":
        amber["biological_views"]["after"]["destination"] = "/missing/pdb"
    elif failure == "identity":
        amber["case"] = "wrong"
    elif failure == "sites":
        case["sites"].pop()
    elif failure == "force":
        case["force_converged"] = False
    elif failure == "mapping":
        amber["biological_views"]["after"]["coordinates_and_other_fields_identical"] = (
            False
        )
    elif failure == "sha":
        amber["biological_views"]["after"]["destination_sha256"] = "invalid"
    elif failure == "receipt":
        case["acceptance_receipt"] = "/missing/receipt"
    with pytest.raises((ValueError, FileNotFoundError)):
        qualify(case, amber, 1)


def test_invalid_canonical_numbering(tmp_path: Path) -> None:
    """Sequential Amber numbering cannot masquerade as biological numbering."""
    path = tmp_path / "bad.pdb"
    path.write_text("ATOM      1  CA  ALA A   1      1.000   1.000   1.000\n")
    with pytest.raises(ValueError, match="numbering"):
        validate_pdb(path)


def test_publish_real_reports(tmp_path: Path) -> None:
    """All current real reports publish checksum-complete immutable snapshots."""
    root = tmp_path / "inspection"
    snapshot = publish(
        ROOT / "analysis/nyl12_design_inspection/source_allowlist.json", root
    )
    assert (root / "current").resolve() == snapshot
    rows = list(csv.DictReader((snapshot / "model_metrics_full.csv").open()))
    assert len(rows) >= 26
    assert all(row["candidate"] != "WT" for row in rows)
    assert all((snapshot / row["inspection_pdb"]).exists() for row in rows)
    assert "MANIFEST.sha256" in (snapshot / "TRANSFER_FILES.txt").read_text()
