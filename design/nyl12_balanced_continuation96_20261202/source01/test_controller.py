"""Exercise the full finite native-canary gate without scientific calculations."""

from datetime import datetime, timedelta, timezone
import json
from pathlib import Path
import sys
from types import SimpleNamespace

import pytest

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
import run_campaign as controller  # noqa: E402


@pytest.mark.parametrize("accepted", [True, False])
def test_native_canary_gate_controls_all_later_dispatch(
    tmp_path: Path, monkeypatch: pytest.MonkeyPatch, accepted: bool
) -> None:
    """A failed downstream gate permits six canaries but zero cohort waves."""
    future = (datetime.now(timezone.utc) + timedelta(hours=1)).isoformat()
    (tmp_path / "pipeline_plan01.json").write_text(json.dumps({"deadline": future}))
    generation = tmp_path / "generation"
    generation.mkdir()
    (generation / "scientific_acceptance.json").write_text(
        json.dumps({"accepted": True, "unique_count": 96})
    )
    up = tmp_path / "upstream"
    up.mkdir()
    gate = up / "gate.json"
    gate.write_text(
        json.dumps({"accepted": accepted, **dict.fromkeys(controller.FIELDS, True)})
    )
    candidates = [
        {
            "candidate": f"continued_{i:03d}",
            "record": "record",
            "protection": "receipt",
            "gpu_uuid": "GPU-test",
        }
        for i in range(1, 4)
    ]
    cases = [
        {"candidate": r["candidate"], "identity": f"{r['candidate']}_{s}"}
        for r in candidates
        for s in range(2)
    ]
    (up / "wave01.json").write_text(
        json.dumps(
            {
                "candidates": candidates,
                "seeds": [3, 4],
                "cases": cases,
                "expansion_gate": str(gate),
            }
        )
    )
    waves = []
    monkeypatch.setattr(controller, "CAMPAIGN", tmp_path)
    monkeypatch.setattr(controller, "journal", lambda *args: None)
    monkeypatch.setattr(controller, "stage", lambda *args: None)

    monkeypatch.setitem(
        sys.modules, "rolling_upstream", SimpleNamespace(run=waves.append)
    )
    if accepted:
        controller.main()
        assert [p.name for p in waves] == [
            "canary01.json",
            "wave01.json",
            "wave02.json",
        ]
    else:
        with pytest.raises(ValueError, match="canarygatefailed"):
            controller.main()
        assert [p.name for p in waves] == ["canary01.json"]
        assert json.loads((tmp_path / "state.json").read_text())["status"] == "failed"
    canary = json.loads((up / "canary01.json").read_text())
    assert len(canary["cases"]) == 6
    assert len(canary["candidates"]) == 3
    assert canary["max_models"] == 8
