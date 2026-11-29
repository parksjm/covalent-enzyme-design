"""Bounded execution regression tests without server or model calls."""

import copy
import json
from pathlib import Path
from types import SimpleNamespace

import pytest

import dispatch_controls as dispatch

BASE = dispatch.BASE
CONFIG = json.loads((BASE / "config.json").read_text())


@pytest.mark.parametrize("fail_wt", [False, True])
def test_six_budget_and_WT_gate(
    tmp_path: Path, monkeypatch: pytest.MonkeyPatch, fail_wt: bool
) -> None:
    """Execute exact six cases or hold five on first-WT failure; never dispatch Amber."""
    config = copy.deepcopy(CONFIG)
    run = tmp_path / "run"
    run.mkdir()
    for case in config["cases"]:
        case["output"] = str(tmp_path / "outputs" / case["identity"])
    request = json.loads(Path(config["server_request"]).read_text())
    request["output_directory"] = str(tmp_path / "fresh_msa")
    query = tmp_path / "request.json"
    query.write_text(json.dumps(request))
    config["server_request"] = str(query)
    (tmp_path / "config.json").write_text(json.dumps(config))
    (run / "release.json").write_text(
        json.dumps(
            dict(
                approved_for_launch=True,
                max_models=6,
                source_sha256={"fixture": "fixed"},
            )
        )
    )
    monkeypatch.setattr(dispatch, "BASE", tmp_path)
    monkeypatch.setattr(dispatch, "RUN", run)
    monkeypatch.setattr(dispatch, "verify", lambda _: None)
    checks = []
    monkeypatch.setattr(
        dispatch, "validate", lambda _, check_msa=False: checks.append(check_msa)
    )
    monkeypatch.setattr(dispatch, "resource_gate", lambda _: None)
    calls = []
    provider = dict(
        sequences={
            row["candidate"]: dict(
                alpha=row["alpha_sequence"], beta=row["beta_sequence"]
            )
            for row in config["candidates"]
        }
    )

    def execute(argv: list, log: Path, seconds: int, environment: dict) -> None:
        calls.append((argv, seconds, environment))
        if log.name == "fresh_MSA.log":
            output = Path(request["output_directory"])
            output.mkdir()
            (output / "ready.json").write_text(json.dumps(provider))
        elif log.name == "native_QC.log":
            (log.parent / "assessment.json").write_text(
                json.dumps(dict(physically_accepted=not fail_wt))
            )

    monkeypatch.setattr(dispatch, "bounded", execute)
    if fail_wt:
        with pytest.raises(RuntimeError, match="first WT"):
            dispatch.run()
    else:
        dispatch.run()
        assert json.loads((run / "terminal.json").read_text())["models"] == 6
    predictions = [argv for argv, _, _ in calls if "--model" in argv]
    assert len(predictions) == (1 if fail_wt else 6)
    assert all("--seed" in argv for argv in predictions)
    assert checks == [False, True]
    assert sum("prepare_native_msas.py" in str(argv) for argv, _, _ in calls) == 1
    assert not any("pmemd" in str(argv) for argv, _, _ in calls)
    assert all(seconds <= 10800 for _, seconds, _ in calls)


def test_runtime_tree_and_global_budget(
    tmp_path: Path, monkeypatch: pytest.MonkeyPatch
) -> None:
    """Require GNU process-tree bound and reject exhausted global time."""
    monkeypatch.setattr(dispatch, "BASE", tmp_path)
    (tmp_path / "config.json").write_text("{}")
    monkeypatch.setattr(dispatch, "journal", lambda *_: None)
    calls = []
    monkeypatch.setattr(
        dispatch.subprocess,
        "run",
        lambda argv, **kwargs: (
            calls.append(argv)
            or SimpleNamespace(returncode=0, check_returncode=lambda: None)
        ),
    )
    dispatch.bounded(["native", "predict"], tmp_path / "native.log", 10800, {})
    assert calls[0][:3] == ["/usr/bin/timeout", "--kill-after=30s", "10800s"]
    with pytest.raises(TimeoutError):
        dispatch.bounded(["native"], tmp_path / "never.log", 0, {})


def test_canonical_mapping_rejects_wrong_query_and_seed() -> None:
    """Reject WT alignments relabelled as mutant and undeclared prediction seeds."""
    provider = dict(
        sequences={
            "relay20261129_04": dict(
                alpha=CONFIG["candidates"][0]["alpha_sequence"],
                beta=CONFIG["candidates"][0]["beta_sequence"],
            )
        }
    )
    with pytest.raises(ValueError, match="sequence mismatch"):
        dispatch.identity_guard(
            CONFIG, dict(candidate="relay20261129_04", actual_seed=2026113001), provider
        )
    row = CONFIG["candidates"][0]
    provider["sequences"]["WT"] = dict(
        alpha=row["alpha_sequence"], beta=row["beta_sequence"]
    )
    with pytest.raises(ValueError, match="seed"):
        dispatch.identity_guard(CONFIG, dict(candidate="WT", actual_seed=7), provider)


def test_resource_gate_finite_samples(monkeypatch: pytest.MonkeyPatch) -> None:
    """Require two successive clean CPU/GPU samples without any process takeover."""
    checks = iter([False, True, True])
    gate = SimpleNamespace(
        resources=lambda: {}, resource_ready=lambda **_: next(checks)
    )
    monkeypatch.setattr(
        dispatch.importlib.util,
        "spec_from_file_location",
        lambda *_: SimpleNamespace(loader=SimpleNamespace(exec_module=lambda _: None)),
    )
    monkeypatch.setattr(dispatch.importlib.util, "module_from_spec", lambda _: gate)
    monkeypatch.setattr(dispatch.time, "sleep", lambda _: None)
    monkeypatch.setattr(dispatch.time, "monotonic", lambda: 0)
    dispatch.resource_gate(1)
    with pytest.raises(TimeoutError):
        dispatch.resource_gate(0)


def test_real_native_MSA_cli_requires_and_accepts_request_flag(
    tmp_path: Path, monkeypatch: pytest.MonkeyPatch
) -> None:
    """Exercise the unchanged native preparer's actual argparse entry point offline."""
    import importlib.util
    import sys

    source = BASE / "source/prepare_native_msas.py"
    spec = importlib.util.spec_from_file_location("native_cli", source)
    native = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(native)
    request = tmp_path / "request.json"
    request.write_text("{}")
    seen = []
    monkeypatch.setattr(native, "prepare", lambda path: seen.append(path))
    monkeypatch.setattr(sys, "argv", [str(source), "--request", str(request)])
    native.main()
    assert seen == [request.resolve()]
    monkeypatch.setattr(sys, "argv", [str(source), str(request)])
    with pytest.raises(SystemExit) as failure:
        native.main()
    assert failure.value.code == 2
