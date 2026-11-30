"""Exercise the real scorer's native schema and prospective coordinator handoff."""

from __future__ import annotations

import importlib.util
import json
from pathlib import Path
import signal
from types import SimpleNamespace

import pytest

from nyl12_covalent.design_pipeline_builder import build_plan
from test_design_pipeline_builder import spec_fixture

SOURCE = (
    Path(__file__).resolve().parents[1]
    / "design/nyl12_tail_pilot_20261129/downstream_source"
)


def module(name: str) -> object:
    """Load the actual callback implementation rather than a mirrored schema."""
    spec = importlib.util.spec_from_file_location(name, SOURCE / f"{name}.py")
    result = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(result)
    return result


def test_actual_scorer_accepts_original_native_receipt(
    tmp_path: Path, monkeypatch: pytest.MonkeyPatch
) -> None:
    """The original predictor receipt supplies actual_seed and argv for native mapping."""
    scorer = module("native_case")
    case = "WT_seed_1"
    native = tmp_path / "native" / case / "native_prediction.json"
    native.parent.mkdir(parents=True)
    folder = tmp_path / "boltz_results" / "predictions" / case
    folder.mkdir(parents=True)
    cif = folder / f"{case}_model_0.cif"
    for name in (
        cif.name,
        f"pae_{cif.stem}.npz",
        f"confidence_{cif.stem}.json",
        f"plddt_{cif.stem}.npz",
    ):
        (folder / name).write_text("original native artifact")
    structure = folder.parents[1] / "processed/structures" / f"{case}.npz"
    structure.parent.mkdir(parents=True)
    structure.write_text("original native tokenizer structure")
    native.write_text(
        json.dumps(
            dict(
                candidate="WT",
                actual_seed=1,
                exit_status=0,
                command=["/qualified/bin/boltz"],
                prediction_cif=str(cif),
            )
        )
    )
    assessment, runtime, qualification = [
        tmp_path / name
        for name in ("assessment.json", "runtime.json", "qualification.json")
    ]
    assessment.write_text(
        json.dumps(
            dict(
                candidate="WT",
                actual_seed=1,
                physically_accepted=True,
                protein_pairing={
                    "protomer_groups": [],
                    "physical_pairs_verified": True,
                },
            )
        )
    )
    runtime.write_text("{}")
    qualification.write_text("{}")
    monkeypatch.setattr(scorer, "verify_runtime", lambda value: None)
    monkeypatch.setattr(scorer, "require_qualification", lambda *args: None)

    def mapping_process(command: list[str], **kwargs: object) -> SimpleNamespace:
        Path(command[command.index("--output") + 1]).write_text("{}")
        return SimpleNamespace(returncode=0)

    monkeypatch.setattr(scorer.subprocess, "run", mapping_process)
    captured = []
    monkeypatch.setattr(
        scorer,
        "score_model_raw",
        lambda *args: captured.append(args) or {"status": "completed"},
    )
    result = scorer.score_case(
        native,
        assessment,
        tmp_path / "metrics/native_ipsae2" / case,
        runtime,
        qualification,
    )
    assert result["status"] == "completed"
    assert captured[0][0]["seed"] == 1
    assert captured[0][0]["original_native_receipt"]["path"] == str(native)


def test_scoring_continuation_preserves_running_amber(
    tmp_path: Path, monkeypatch: pytest.MonkeyPatch
) -> None:
    """Only failed scoring resets; the parent coordinator is signalled under its lock."""
    continuation = module("prepare_scoring_continuation")
    spec = spec_fixture(tmp_path)
    parent = tmp_path / "parent"
    parent.mkdir()
    plan = build_plan(spec, parent / "plan.json")
    (parent / "state").mkdir()
    amber = {"status": "submitted", "command": ["accepted existing engine"]}
    state = dict(
        plan_sha256="parent",
        started_unix=1,
        cases={
            "WT_seed_1": {
                "amber": amber,
                "ipsae2": {"status": "failed", "error": "wrong receipt schema"},
            }
        },
    )
    (parent / "state/state.json").write_text(json.dumps(state))
    upstream = tmp_path / "upstream.json"
    upstream.write_text(
        json.dumps(
            {
                "cases": [
                    {
                        "identity": "WT_seed_1",
                        "native_prediction": "/original/native_prediction.json",
                    }
                ]
            }
        )
    )
    monkeypatch.setattr(
        continuation.subprocess,
        "run",
        lambda *args, **kwargs: SimpleNamespace(stdout="999999\n"),
    )
    original_read = Path.read_bytes

    def read_bytes(path: Path) -> bytes:
        if str(path) == "/proc/999999/cmdline":
            return ("python\x00WATCH\x00" + str(parent / "plan.json") + "\x00").encode()
        return original_read(path)

    monkeypatch.setattr(Path, "read_bytes", read_bytes)
    signals = []
    monkeypatch.setattr(
        continuation.os, "kill", lambda pid, sig: signals.append((pid, sig))
    )
    output = tmp_path / "score03"
    path = continuation.continue_scoring(parent, upstream, output)
    revised = json.loads(path.read_text())
    stage = revised["cases"][0]["stages"]["ipsae2"]
    assert (
        stage["command"][stage["command"].index("--native-receipt") + 1]
        == "/original/native_prediction.json"
    )
    assert revised["cases"][0]["stages"]["amber"] == plan["cases"][0]["stages"]["amber"]
    adopted = json.loads((output / "state/state.json").read_text())
    assert adopted["cases"]["WT_seed_1"]["amber"] == amber
    assert adopted["cases"]["WT_seed_1"]["ipsae2"]["status"] == "pending_dependencies"
    assert signals == [(999999, signal.SIGTERM)]
    assert json.loads((parent / "state/state.json").read_text()) == state
