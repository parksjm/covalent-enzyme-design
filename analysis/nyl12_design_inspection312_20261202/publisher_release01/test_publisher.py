"""Verify prospective publication isolation, strict source pins and change detection."""

import json
from pathlib import Path
import sys

import pytest

sys.path.insert(0, str(Path(__file__).resolve().parent))
import publisher  # noqa: E402


def test_existing_reports_survive_until_new_builder_and_changed_evidence(
    tmp_path: Path, monkeypatch: pytest.MonkeyPatch
) -> None:
    """Missing future reports stay pending; accepted new batches trigger one update."""
    root = tmp_path / "root"
    original = root / "analysis/nyl12_design_inspection/current"
    original.mkdir(parents=True)
    report = root / "old.json"
    report.write_text("{}")
    source = {"name": "old216", "ranking": str(report), "report": str(report)}
    (original / "inspection_authoritative.json").write_text(
        json.dumps({"policy": {"sources": [source]}})
    )
    here, output, campaign = (
        tmp_path / "release",
        tmp_path / "output",
        tmp_path / "campaign",
    )
    for p in [here, output, campaign / "downstream"]:
        p.mkdir(parents=True)
    pin = here / "pin.txt"
    pin.write_text("frozen")
    (here / "closure.json").write_text(
        json.dumps({"source_sha256": {str(pin): publisher.digest(pin)}})
    )
    monkeypatch.setattr(publisher, "ROOT", root)
    monkeypatch.setattr(publisher, "HERE", here)
    monkeypatch.setattr(publisher, "OUTPUT", output)
    monkeypatch.setattr(publisher, "CAMPAIGN", campaign)
    calls = []

    def publish(config: Path, destination: Path) -> Path:
        calls.append(json.loads(config.read_text())["sources"])
        return destination / "snapshot"

    monkeypatch.setattr(publisher, "publish", publish)
    assert publisher.cycle()["state"] == "waiting_new96_downstream_builder"
    assert calls == [[source]]
    release = campaign / "downstream/release01"
    release.mkdir()
    for name in ["builder_spec.json", "cohort_metadata.json"]:
        (release / name).write_text("{}")
    (campaign / "downstream/publication_config01.json").write_text(
        json.dumps({"release": str(release)})
    )
    new_report = root / "new.json"
    new_report.write_text("{}")
    new = {"name": "continued96", "ranking": str(new_report), "report": str(new_report)}
    monkeypatch.setattr(publisher, "collect_ready", lambda *args: [new])
    assert publisher.cycle()["state"] == "collecting_qualified96"
    assert calls[-1] == [source, new]
    publisher.cycle()
    assert len(calls) == 2
    assert json.loads((original / "inspection_authoritative.json").read_text())[
        "policy"
    ]["sources"] == [source]
    pin.write_text("changed")
    with pytest.raises(ValueError, match="Changed frozen"):
        publisher.cycle()
