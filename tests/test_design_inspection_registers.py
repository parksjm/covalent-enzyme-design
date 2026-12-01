"""Private-evidence integration checks; numeric public fixtures run separately."""

from __future__ import annotations

import csv
import json
from copy import deepcopy
from pathlib import Path

import pytest

from nyl12_covalent import design_inspection_registers as target

ROOT = Path(__file__).resolve().parents[1]
REPORT = (
    ROOT
    / "analysis/nyl12_design_inspection/partial_core16_21/metrics/final_full_metrics.json"
)


pytestmark = pytest.mark.skipif(
    not REPORT.is_file()
    or not (
        ROOT / "analysis/nyl12_design_inspection/current/model_metrics_full.csv"
    ).is_file(),
    reason="Integration check requires retained private endpoint evidence",
)


@pytest.fixture(params=["full_06", "full_10"])
def evidence(request: pytest.FixtureRequest, tmp_path: Path) -> tuple[dict, dict]:
    """Copy numeric evidence while retaining immutable coordinate inputs."""
    name = request.param
    records = csv.DictReader(
        (
            ROOT / "analysis/nyl12_design_inspection/current/model_metrics_full.csv"
        ).open()
    )
    result = next(
        dict(r) for r in records if r["candidate"] == name and r["seed"] == "2026113003"
    )
    data = json.loads(REPORT.read_text())
    amber = next(a for a in data["Amber"] if a["case"] == result["case"])
    geometry = Path(amber["relaxed_pdb"]).parent / "geometry_any_amide.json"
    native = Path(amber["receipt"]).parent / "amber/native_identity_acceptance.json"
    (tmp_path / "amber").mkdir()
    (tmp_path / "geometry_any_amide.json").write_bytes(geometry.read_bytes())
    (tmp_path / "amber/native_identity_acceptance.json").write_bytes(
        native.read_bytes()
    )
    return result, {
        **amber,
        "receipt": str(tmp_path / "receipt.json"),
        "relaxed_pdb": str(tmp_path / "relaxed.pdb"),
    }


def test_exact_sites_namespace_and_unchanged_metrics(
    evidence: tuple[dict, dict],
) -> None:
    result, amber = evidence
    original = deepcopy(result)
    target.enrich(result, amber)
    assert len(result["register_all_amides"]) == 48
    for site in ("AE", "BF", "CG", "DH"):
        assert result[f"{site}_herschlag_phi"] == original[f"{site}_herschlag_phi"]
        assert result[f"{site}_d1"] == original[f"{site}_d1"]
        expected = (
            ("C54", "C54", 2, 2)
            if result["candidate"] == "full_06"
            else ("C55", "C53", 3, 1)
        )
        assert (
            result[f"{site}_inspection_carbonyl_c"],
            result[f"{site}_native_carbonyl_c"],
            result[f"{site}_acyl_fragment_monomers"],
            result[f"{site}_leaving_fragment_monomers"],
        ) == expected
        assert result[f"{site}_nearest_carbonyl_c"] == expected[0]
        assert result[f"{site}_phi_sign"] == 1


def test_nearest_is_separate_from_selected(evidence: tuple[dict, dict]) -> None:
    result, amber = evidence
    path = Path(amber["relaxed_pdb"]).parent / "geometry_any_amide.json"
    geometry = json.loads(path.read_text())
    row = next(
        r
        for r in geometry["all_amide_site_rows"]
        if r["site"] == "AE" and r["carbonyl_c"] != result["AE_carbonyl_c"]
    )
    row = next(
        r
        for r in geometry["all_amide_site_rows"]
        if r["site"] == "AE" and r["carbonyl_c"] == "C52"
    )
    row.update(d1=1.0, herschlag_phi=-90.0)
    path.write_text(json.dumps(geometry))
    selected = result["AE_carbonyl_c"]
    target.enrich(result, amber)
    assert result["AE_inspection_carbonyl_c"] == selected
    assert result["AE_nearest_carbonyl_c"] != selected
    assert result["AE_nearest_phi_sign"] == -1
    assert result["AE_nearest_register_label"] == "L4->L3"
    assert result["AE_nearest_products_acyl_leaving"] == "1+3"
    assert result["AE_phi_sign"] == 1


@pytest.mark.parametrize(
    "failure", ["graph", "source", "count", "selected", "pdb", "metric"]
)
def test_invalid_evidence_fails(
    evidence: tuple[dict, dict],
    failure: str,
    monkeypatch: pytest.MonkeyPatch,
    tmp_path: Path,
) -> None:
    result, amber = evidence
    path = Path(amber["relaxed_pdb"]).parent / "geometry_any_amide.json"
    geometry = json.loads(path.read_text())
    if failure == "graph":
        monkeypatch.setattr(target, "GRAPH_SHA", "wrong")
    elif failure == "source":
        geometry["source_graph_sha256"] = "wrong"
    elif failure == "count":
        geometry["all_amide_site_rows"].pop()
    elif failure == "selected":
        result["AE_carbonyl_c"] = "missing"
    elif failure == "pdb":
        bad = tmp_path / "empty.pdb"
        bad.write_text("END\n")
        result["source_pdb"] = str(bad)
    else:
        result["AE_d1"] = -1
    path.write_text(json.dumps(geometry))
    with pytest.raises(ValueError):
        target.enrich(result, amber)
