"""Tests for preserving the recorded native generation arguments."""

from pathlib import Path
import importlib.util

import pytest

SPEC = importlib.util.spec_from_file_location(
    "replay", Path(__file__).parents[1] / "scripts/replay_nyl12_design_command.py"
)
assert SPEC is not None and SPEC.loader is not None
MODULE = importlib.util.module_from_spec(SPEC)
SPEC.loader.exec_module(MODULE)


def test_only_declared_fields_change(tmp_path: Path) -> None:
    """Long mask/tie/context flags survive an explicit bounded replay."""
    original = [
        "python",
        "run.py",
        "--out_folder",
        "old",
        "--seed",
        "1",
        "--number_of_batches",
        "6",
        "--symmetry_residues",
        "E3,F3,G3,H3",
        "--temperature",
        "0.1",
    ]
    result = MODULE.prepare_command(original, tmp_path / "fresh", 17, 2)
    assert original[3] == "old"
    assert result == [
        "python",
        "run.py",
        "--out_folder",
        str(tmp_path / "fresh"),
        "--seed",
        "17",
        "--number_of_batches",
        "2",
        "--symmetry_residues",
        "E3,F3,G3,H3",
        "--temperature",
        "0.1",
    ]


@pytest.mark.parametrize("seed,samples", [(0, 1), (1, 0)])
def test_invalid_budget_fails(tmp_path: Path, seed: int, samples: int) -> None:
    """An invalid draw request cannot be silently substituted."""
    with pytest.raises(ValueError):
        MODULE.prepare_command([], tmp_path / "fresh", seed, samples)


def test_existing_output_and_missing_flag_fail(tmp_path: Path) -> None:
    """An existing destination and incomplete recorded command are rejected."""
    with pytest.raises(ValueError):
        MODULE.prepare_command([], tmp_path, 1, 1)
    with pytest.raises(ValueError):
        MODULE.prepare_command([], tmp_path / "fresh", 1, 1)


@pytest.fixture
def cli_case(tmp_path: Path, monkeypatch: pytest.MonkeyPatch) -> dict:
    """Create isolated engine placeholders and pin their contents for CLI tests."""
    import hashlib
    import json

    files = {}
    for name in ("engine.py", "checkpoint.pt", "parent.pdb", "runtime.py"):
        path = tmp_path / name
        path.write_text("isolated fixture; never execute\n")
        files[name] = path
    command = [
        "fixture-python",
        str(files["engine.py"]),
        "--out_folder",
        "old",
        "--seed",
        "1",
        "--number_of_batches",
        "6",
        "--temperature",
        "0.1",
        "--symmetry_residues",
        "E3,F3,G3,H3",
        "--checkpoint_ligand_mpnn",
        str(files["checkpoint.pt"]),
        "--pdb_path",
        str(files["parent.pdb"]),
    ]
    template = tmp_path / "template.json"
    template.write_text(json.dumps(command))
    environment = {"PYTHONPATH": str(tmp_path), "OMP_NUM_THREADS": "2"}
    manifest = tmp_path / "manifest.json"
    manifest.write_text(
        json.dumps(
            {
                "baseline": {"environment": environment},
                "source_sha256": {
                    str(files["runtime.py"]): hashlib.sha256(
                        files["runtime.py"].read_bytes()
                    ).hexdigest()
                },
            }
        )
    )
    output = tmp_path / "native"
    argv = [
        "replay",
        "--template-command",
        str(template),
        "--generation-manifest",
        str(manifest),
        "--output",
        str(output),
        "--seed",
        "17",
        "--samples",
        "2",
    ]
    monkeypatch.setattr("sys.argv", argv)
    calls = []
    monkeypatch.setattr(
        MODULE.subprocess, "run", lambda *args, **kwargs: calls.append((args, kwargs))
    )
    return {
        "command": command,
        "environment": environment,
        "output": output,
        "record": tmp_path / "native.command.json",
        "calls": calls,
        "argv": argv,
        "files": files,
        "template": template,
        "manifest": manifest,
    }


def test_cli_export_never_runs_engine(cli_case: dict) -> None:
    """Export binds source hashes while leaving the engine completely uncalled."""
    import hashlib
    import json

    MODULE.main()
    payload = json.loads(cli_case["record"].read_text())
    assert payload["executed"] is False
    assert cli_case["calls"] == []
    assert not cli_case["output"].exists()
    assert payload["environment_overrides"] == cli_case["environment"]
    assert payload["command"] == MODULE.prepare_command(
        cli_case["command"], cli_case["output"], 17, 2
    )
    for name in ("template", "manifest"):
        path = cli_case[name]
        assert (
            payload["source_sha256"][str(path)]
            == hashlib.sha256(path.read_bytes()).hexdigest()
        )


def test_cli_execute_passes_exact_argv_and_environment(
    cli_case: dict, monkeypatch: pytest.MonkeyPatch
) -> None:
    """Explicit execution forwards unchanged flags through a mocked subprocess."""
    import json

    monkeypatch.setenv("NYL12_FIXTURE_PARENT_ENV", "retained")
    cli_case["argv"].append("--execute")
    MODULE.main()
    assert len(cli_case["calls"]) == 1
    args, kwargs = cli_case["calls"][0]
    assert args == (
        MODULE.prepare_command(cli_case["command"], cli_case["output"], 17, 2),
    )
    assert kwargs["check"] is True
    assert kwargs["env"]["NYL12_FIXTURE_PARENT_ENV"] == "retained"
    assert all(kwargs["env"][k] == v for k, v in cli_case["environment"].items())
    assert json.loads(cli_case["record"].read_text())["executed"] is True


@pytest.mark.parametrize("existing", ["output", "record"])
def test_cli_existing_destination_prevents_execution(
    cli_case: dict, existing: str
) -> None:
    """Neither previous native outputs nor exported records can be overwritten."""
    target = cli_case[existing]
    if existing == "output":
        target.mkdir()
    else:
        target.write_text("original record")
    cli_case["argv"].append("--execute")
    with pytest.raises((ValueError, FileExistsError)):
        MODULE.main()
    assert cli_case["calls"] == []
    if existing == "record":
        assert target.read_text() == "original record"


def test_cli_changed_qualified_source_prevents_export(cli_case: dict) -> None:
    """A changed runtime source fails before export or engine invocation."""
    cli_case["files"]["runtime.py"].write_text("changed source")
    cli_case["argv"].append("--execute")
    with pytest.raises(ValueError, match="Qualified source changed"):
        MODULE.main()
    assert not cli_case["record"].exists()
    assert cli_case["calls"] == []
