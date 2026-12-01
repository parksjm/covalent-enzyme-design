"""Exercise the frozen controller gate using an actual valid negative endpoint."""

from __future__ import annotations
import importlib.util
import json
from pathlib import Path
import sys
import pytest

SOURCE = Path(__file__).resolve().parents[1] / "source02"
sys.path.insert(0, str(SOURCE))
spec = importlib.util.spec_from_file_location(
    "balanced_controller", SOURCE / "controller.py"
)
assert spec and spec.loader
controller = importlib.util.module_from_spec(spec)
spec.loader.exec_module(controller)
REPO = Path("/data/jpc/covalent-enzyme-design")


def setup_gate(
    tmp_path: Path, monkeypatch: pytest.MonkeyPatch, *, chemical: bool
) -> Path:
    """Route main through real negative chemical geometry and isolated receipts."""
    baseline = (
        REPO
        / "design/nyl12_tail_pilot_20261129/downstream/release04/metrics/final_full_metrics.json"
    )
    report = json.loads(baseline.read_text())
    negative = next(
        c
        for c in report["Amber"]
        if c.get("status") == "completed" and c["after_AB"] == 0
    )
    receipt = json.loads(Path(negative["receipt"]).read_text())
    assert receipt["postprocess"]["snapshots"]["after"]["assigned_ab_count"] == 0
    receipt["chemical_after_accepted"] = chemical
    actual = tmp_path / "actual_negative_receipt.json"
    actual.write_text(json.dumps(receipt))
    downstream = tmp_path / "downstream"
    downstream.mkdir()
    upstream = tmp_path / "upstream"
    upstream.mkdir()
    cases = [
        {"candidate": name}
        for name in [
            "WT",
            "WT",
            "balanced_001",
            "balanced_001",
            "balanced_002",
            "balanced_002",
            "balanced_003",
            "balanced_003",
        ]
    ]
    cases.extend({"candidate": f"other_{i}"} for i in range(282))
    (upstream / "cohort_all.json").write_text(
        json.dumps({"cases": cases, "overall_cutoff": "2030-01-01T00:00:00+00:00"})
    )
    (downstream / "launch_manifest02.json").write_text(
        json.dumps(
            {
                "overall_deadline_unix": 1893456000.0,
                "source_sha256": {},
                "baseline_directory": str(tmp_path),
            }
        )
    )
    monkeypatch.setattr(controller, "OUT", downstream)
    monkeypatch.setattr(controller, "CAMPAIGN", tmp_path)
    monkeypatch.setattr(controller, "journal", lambda *args: None)
    monkeypatch.setattr(controller, "require_idle_gpus", lambda *args: [])
    monkeypatch.setattr(
        controller,
        "run",
        lambda *args: {
            "status": "completed",
            "Amber": [{"receipt": str(actual)} for _ in range(8)],
        },
    )
    monkeypatch.setattr(controller, "publish_combined", lambda *args: {"ranked": []})
    return downstream


def test_actual_zero_ab_geometry_qualifies_workflow(
    tmp_path: Path, monkeypatch: pytest.MonkeyPatch
) -> None:
    """A chemically valid negative screen must release the bounded cohort."""
    downstream = setup_gate(tmp_path, monkeypatch, chemical=True)
    controller.main()
    assert (
        json.loads((downstream / "canary_acceptance.json").read_text())["accepted"]
        is True
    )


def test_actual_geometry_with_failed_chemistry_cannot_release(
    tmp_path: Path, monkeypatch: pytest.MonkeyPatch
) -> None:
    """Geometry counts cannot override chemical rejection."""
    downstream = setup_gate(tmp_path, monkeypatch, chemical=False)
    with pytest.raises(ValueError, match="scientific acceptance"):
        controller.main()
    assert not (downstream / "canary_acceptance.json").exists()
