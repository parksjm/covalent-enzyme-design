"""Reject Amber filename truncation while retaining exact source/input identities."""

from __future__ import annotations

import hashlib
import json
from pathlib import Path
import subprocess

import pytest

from nyl12_covalent.amber_relative_paths import relative_amber_argv
from nyl12_covalent.design_model_relaxation import _run


def test_native_run_rewrites_long_paths_without_changing_inputs(
    tmp_path: Path, monkeypatch: pytest.MonkeyPatch
) -> None:
    """A >256-byte absolute path reaches native execution through short equivalent filenames."""
    parent = tmp_path / ("cohort_" + "a" * 100) / ("candidate_" + "b" * 100)
    work, system = parent / "minimization_attempt01", parent / "prepared_system"
    work.mkdir(parents=True)
    system.mkdir()
    topology, restart = system / "complex.prmtop", system / "complex.rst7"
    topology.write_bytes(b"retained topology")
    restart.write_bytes(b"retained coordinates")
    mdin = work / "min.in"
    mdin.write_text("unchanged minimization")
    assert len(str(topology).encode()) >= 256
    command = [
        "/qualified/bin/pmemd.cuda_SPFP",
        "-O",
        "-i",
        str(mdin),
        "-p",
        str(topology),
        "-c",
        str(restart),
        "-o",
        str(work / "min.out"),
        "-r",
        str(work / "min.rst7"),
    ]
    captured = []

    def native(argv: list[str], **kwargs: object) -> subprocess.CompletedProcess:
        captured.append(argv)
        assert kwargs["cwd"] == work
        for flag, expected in [("-i", mdin), ("-p", topology), ("-c", restart)]:
            actual = argv[argv.index(flag) + 1]
            assert len(actual.encode()) < 256
            assert (work / actual).resolve() == expected
            assert (work / actual).read_bytes() == expected.read_bytes()
        return subprocess.CompletedProcess(argv, 0)

    monkeypatch.setattr("nyl12_covalent.design_model_relaxation.subprocess.run", native)
    log = work / "commands.jsonl"
    events = []
    result = _run(
        command, work, {}, work / "engine.log", log, [mdin, topology, restart], events
    )
    assert result.returncode == 0
    record = json.loads(log.read_text())
    assert record["argv"] == captured[0]
    assert (
        record["input_sha256"][str(restart)]
        == hashlib.sha256(restart.read_bytes()).hexdigest()
    )
    assert events[0]["returncode"] == 0
    assert command[command.index("-p") + 1] == str(topology)


@pytest.mark.parametrize(
    "flag", ["-i", "-p", "-c", "-o", "-r", "-x", "-inf", "-ref", "-e", "-v"]
)
def test_every_amber_filename_flag_uses_same_identity(
    tmp_path: Path, flag: str
) -> None:
    """Every supported native filename is equivalent relative to explicit cwd."""
    target = tmp_path.parent / "retained_input"
    argv = relative_amber_argv(
        ["/qualified/pmemd.cuda_SPFP", flag, str(target)], tmp_path
    )
    assert (tmp_path / argv[2]).resolve() == target


def test_non_amber_command_keeps_argv(tmp_path: Path) -> None:
    """LEAP and other processes retain their exact input arguments."""
    argv = ["/qualified/tleap", "-i", str(tmp_path / "input")]
    assert relative_amber_argv(argv, tmp_path) == argv


def test_missing_path_is_explicit_error(tmp_path: Path) -> None:
    """A malformed native option cannot reach the Fortran engine."""
    with pytest.raises(ValueError, match="Missing Amber pathname"):
        relative_amber_argv(["/qualified/sander", "-i"], tmp_path)


def test_still_long_relative_path_is_rejected(tmp_path: Path) -> None:
    """A relative filename that still exceeds the engine limit must fail."""
    deep = tmp_path.joinpath(*["long" * 30] * 4, "input")
    with pytest.raises(ValueError, match="still too long"):
        relative_amber_argv(["/qualified/pmemd.cuda_SPFP", "-i", str(deep)], tmp_path)
