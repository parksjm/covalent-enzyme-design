"""Ensure terminal failures and missed pose gates never expand the campaign."""

from pathlib import Path
import sys

import pytest

sys.path.insert(0, str(Path(__file__).parent))
import collect_decision as MOD


@pytest.mark.parametrize("mode", ["pass", "pose_fail", "process_fail", "timeout"])
def test_collector_terminal_census(
    tmp_path: Path, monkeypatch: pytest.MonkeyPatch, mode: str
) -> None:
    config = {"output": str(tmp_path), "seeds": [2026112801, 2026112802]}
    path = tmp_path / "config.json"
    MOD.write(path, config)
    monkeypatch.setattr(MOD, "validate_release", lambda config: None)
    monkeypatch.setattr(MOD, "journal", lambda *args: None)
    if mode == "process_fail":
        MOD.write(tmp_path / "worker_2026112801_failed.json", {"error": "failure"})
    elif mode != "timeout":
        for seed in config["seeds"]:
            MOD.write(
                tmp_path / f"worker_{seed}.json",
                {
                    "result": {
                        "seed": seed,
                        "native_accepted": True,
                        "force_converged": True,
                        "chemical_after_accepted": True,
                        "positive_ab_after": int(mode == "pass"),
                    }
                },
            )
    if mode == "timeout":
        with pytest.raises(TimeoutError):
            MOD.collect(path, 0)
    else:
        result = MOD.collect(path, 1)
        assert result["matched_design_followup_scientifically_eligible"] is (
            mode == "pass"
        )
        assert not result["design_followup_launched"]
        with pytest.raises(FileExistsError):
            MOD.collect(path, 1)
