"""Test the new contract adapter independently of the qualified scorer."""

from __future__ import annotations

import json
from pathlib import Path
from types import SimpleNamespace

import pytest

from contracts import model_manifest, pairing_groups
from nyl12_covalent.ipsae2_scoring import file_sha256
import run_sidecar as runner


@pytest.fixture
def native(tmp_path: Path) -> tuple[dict, Path]:
    """Build exact native paths with YAML basename differing from case ID."""
    cif = tmp_path / "native/predictions/WT/WT_model_0.cif"
    cif.parent.mkdir(parents=True)
    paths = [cif] + [
        cif.parent / f"{prefix}_WT_model_0.{suffix}"
        for prefix, suffix in (("confidence", "json"), ("pae", "npz"), ("plddt", "npz"))
    ]
    structure = cif.parents[2] / "processed/structures/WT.npz"
    structure.parent.mkdir(parents=True)
    for path in [*paths, structure]:
        path.write_text("native")
    receipt = tmp_path / "native_prediction.json"
    value = {
        "status": "prediction_completed",
        "exit_status": 0,
        "candidate": "WT",
        "actual_seed": 2026112801,
        "arm": "upstream_server",
        "prediction_cif": str(cif),
        "command": ["/env/boltz", "predict", "/input/WT.yaml"],
        "output_sha256": {str(p): file_sha256(p) for p in paths},
        "runtime": {
            "python": "/env/python",
            "source_root": "/env/source",
            "input_sha256": {},
        },
    }
    receipt.write_text(json.dumps(value))
    return value, receipt


def test_manifest_preserves_native_yaml_basename(native: tuple[dict, Path]) -> None:
    value, path = native
    manifest = model_manifest(value, path)
    assert manifest["case_id"] == "WT_seed_2026112801_upstream_server"
    assert manifest["artifacts"]["structure"]["path"].endswith(
        "processed/structures/WT.npz"
    )
    assert manifest["native_receipt"]["sha256"] == file_sha256(path)


@pytest.mark.parametrize("change", ["failed", "hash", "command", "candidate", "arm"])
def test_reject_bad_contract(native: tuple[dict, Path], change: str) -> None:
    value, path = native
    if change == "failed":
        value["exit_status"] = 1
    elif change == "hash":
        value["output_sha256"] = {}
    elif change == "command":
        value["command"][1] = "other"
    elif change == "candidate":
        value["candidate"] = "../unsafe"
    else:
        value["arm"] = "other"
    with pytest.raises(ValueError):
        model_manifest(value, path)


def test_native_beta_groups() -> None:
    pairing = {
        "physical_pairs": dict(zip("ABCD", "HGFE", strict=True)),
        "physical_pairs_verified": True,
    }
    assert pairing_groups(pairing) == [["A", "H"], ["B", "G"], ["C", "F"], ["D", "E"]]
    pairing["physical_pairs"]["D"] = "H"
    with pytest.raises(ValueError):
        pairing_groups(pairing)


def test_missing_assessment_retains_evidence(tmp_path: Path) -> None:
    result = runner.score_case(tmp_path, tmp_path / "unused", tmp_path, {})
    assert result["status"] == "not_scored_missing_prediction_or_assessment"
    assert not (tmp_path / "unused").exists()


def test_invalid_physical_case_not_scored(native: tuple[dict, Path]) -> None:
    _, path = native
    (path.parent / "assessment.json").write_text(
        json.dumps({"physically_accepted": False})
    )
    result = runner.score_case(path.parent, path.parent / "unused", path.parent, {})
    assert result["status"] == "not_scored_physical_rejection"
    assert result["native_receipt_sha256"] == file_sha256(path)


def test_score_case_native_mapping(
    native: tuple[dict, Path], monkeypatch: pytest.MonkeyPatch
) -> None:
    value, path = native
    assessment = {
        "physically_accepted": True,
        "protein_pairing": {
            "physical_pairs": dict(zip("ABCD", "HGFE", strict=True)),
            "physical_pairs_verified": True,
        },
    }
    (path.parent / "assessment.json").write_text(json.dumps(assessment))
    captured = {}

    def mapping(command: list[str], **kwargs: object) -> SimpleNamespace:
        captured["command"] = command
        target = Path(command[command.index("--output") + 1])
        target.write_text(
            json.dumps(
                {
                    "accepted": True,
                    "artifacts": model_manifest(value, path)["artifacts"],
                }
            )
        )
        return SimpleNamespace(returncode=0)

    def score(model: dict, mapping: dict, runtime: dict, output: Path) -> dict:
        captured["groups"] = mapping["protomer_groups"]
        return {"status": "completed"}

    monkeypatch.setattr(runner.subprocess, "run", mapping)
    monkeypatch.setattr(runner, "score_model_raw", score)
    result = runner.score_case(path.parent, path.parent / "out", path.parent, {})
    assert result["status"] == "completed"
    assert captured["groups"][0] == ["A", "H"]
    assert captured["command"][0] == "/env/python"


def test_pending_primary_workers(
    tmp_path: Path, monkeypatch: pytest.MonkeyPatch
) -> None:
    config = {
        key: str(tmp_path / key)
        for key in ("root", "primary", "output", "runtime", "qualification")
    }
    config["input_sha256"] = {}
    for key in ("runtime", "qualification"):
        Path(config[key]).write_text("{}")
    path = tmp_path / "config.json"
    path.write_text(json.dumps(config))
    monkeypatch.setattr(runner, "verify_runtime", lambda runtime: None)
    monkeypatch.setattr(runner, "require_qualification", lambda receipt, runtime: None)
    assert runner.run(path, watch=False) == {"status": "pending_primary_workers"}


def test_terminal_twelve_cases_isolate_failure(
    tmp_path: Path, monkeypatch: pytest.MonkeyPatch
) -> None:
    config = {
        key: str(tmp_path / key)
        for key in ("root", "primary", "output", "runtime", "qualification")
    }
    config["input_sha256"] = {}
    for key in ("runtime", "qualification"):
        Path(config[key]).write_text("{}")
    path = tmp_path / "config.json"
    path.write_text(json.dumps(config))
    workers = Path(config["primary"]) / "workers"
    workers.mkdir(parents=True)
    for seed in runner.SEEDS:
        (workers / f"seed_{seed}.json").write_text('{"status":"terminal"}')
    results = Path(config["output"]) / "case_results"
    results.mkdir(parents=True)
    cached = f"WT_seed_{runner.SEEDS[0]}_upstream_server"
    (results / f"{cached}.json").write_text('{"status":"completed"}')
    events = []

    def journal(root: Path, phase: str, action: str) -> None:
        events.append((phase, action))

    def score(case: Path, output: Path, root: Path, runtime: dict) -> dict:
        if "relay_prot101_07" in str(case):
            raise ValueError("Explicit mapping failure")
        return {"status": "completed"}

    monkeypatch.setattr(runner, "verify_runtime", lambda runtime: None)
    monkeypatch.setattr(runner, "require_qualification", lambda receipt, runtime: None)
    monkeypatch.setattr(runner, "journal", journal)
    monkeypatch.setattr(runner, "score_case", score)
    result = runner.run(path, watch=False)
    assert len(result["cases"]) == 12
    assert sum(v["status"] == "failed" for v in result["cases"].values()) == 4
    assert len(events) == 24  # Eleven new cases plus summary, each intent/outcome.
    assert (Path(config["output"]) / "summary.json").exists()


def test_journal_command(tmp_path: Path, monkeypatch: pytest.MonkeyPatch) -> None:
    calls = []
    monkeypatch.setattr(
        runner.subprocess, "run", lambda args, **kwargs: calls.append(args)
    )
    runner.journal(tmp_path, "intent", "Bounded scoring")
    assert calls[0][0] == str(tmp_path / ".venv/bin/python")
    assert "Bounded scoring" in calls[0]
