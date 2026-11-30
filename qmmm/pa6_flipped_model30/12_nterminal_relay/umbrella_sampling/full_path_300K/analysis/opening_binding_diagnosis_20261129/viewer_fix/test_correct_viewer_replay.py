"""Verify evidence isolation while preserving the exact qualified algorithm."""

from pathlib import Path
import sys

import pytest
import correct_viewer_replay as replay_module


def test_two_replays_isolate_evidence_and_preserve_qualified_sources(
    tmp_path: Path,
    monkeypatch: pytest.MonkeyPatch,
) -> None:
    """Distinct runs share immutable assets and write no evidence into source."""
    before = replay_module.qualified_hashes()
    original_work = replay_module.qualified.WORK
    original_argv = sys.argv

    def fake_qualified_main() -> None:
        paths = replay_module.qualified.WORK
        assert (
            paths / "reference_manifest.json"
            == replay_module.SOURCE_DIR / "reference_manifest.json"
        )
        assert (
            paths / "test_neb_us_movie_loading.py"
            == replay_module.SOURCE_DIR / "test_neb_us_movie_loading.py"
        )
        (paths / "actual_pull_filter_test.log").write_text(str(paths.evidence))
        assert "--output-directory" in sys.argv

    monkeypatch.setattr(replay_module.qualified, "main", fake_qualified_main)
    for name in ["one", "two"]:
        evidence = tmp_path / name
        replay_module.replay(
            evidence, tmp_path / f"{name}_payload", ["--approved-config-sha256", "test"]
        )
        assert (evidence / "actual_pull_filter_test.log").read_text() == str(evidence)
        assert (evidence / "replay_context.json").is_file()
    assert replay_module.qualified_hashes() == before
    assert replay_module.qualified.WORK is original_work
    assert sys.argv is original_argv


def test_existing_evidence_is_rejected_before_source_or_output_changes(
    tmp_path: Path,
) -> None:
    """Replay never overwrites completed or failed evidence."""
    with pytest.raises(FileExistsError, match="NEW"):
        replay_module.replay(tmp_path, tmp_path / "output", [])
    assert not (tmp_path / "output").exists()


def test_relative_or_overlapping_directories_fail(tmp_path: Path) -> None:
    """Evidence cannot pollute the checksummed payload."""
    with pytest.raises(ValueError, match="absolute"):
        replay_module.replay(Path("relative"), tmp_path / "output", [])
    with pytest.raises(ValueError, match="overlap"):
        replay_module.replay(tmp_path / "new", tmp_path / "new" / "output", [])


def test_unknown_qualified_path_fails_and_exception_restores_context(
    tmp_path: Path,
) -> None:
    """Future v1 path changes require explicit routing qualification."""
    paths = replay_module.ReplayPaths(replay_module.SOURCE_DIR, tmp_path)
    with pytest.raises(ValueError, match="Unqualified"):
        paths / "new_unknown_file"
    original = replay_module.qualified.WORK
    with pytest.raises(RuntimeError, match="failed"):
        with replay_module.replay_context(tmp_path, []):
            raise RuntimeError("failed")
    assert replay_module.qualified.WORK is original


def test_cli_forwards_approved_arguments_and_explicit_paths(
    tmp_path: Path,
    monkeypatch: pytest.MonkeyPatch,
) -> None:
    """The wrapper owns only evidence/output arguments and preserves approval flags."""
    received = []

    def capture(evidence: Path, output: Path, arguments: list[str]) -> None:
        received.append((evidence, output, arguments))

    monkeypatch.setattr(replay_module, "replay", capture)
    replay_module.main(
        [
            "--evidence-directory",
            str(tmp_path / "evidence"),
            "--output-directory",
            str(tmp_path / "payload"),
            "--approved-config-sha256",
            "approved",
        ]
    )
    assert received == [
        (
            tmp_path / "evidence",
            tmp_path / "payload",
            ["--approved-config-sha256", "approved"],
        )
    ]


def test_source_change_is_rejected(
    tmp_path: Path, monkeypatch: pytest.MonkeyPatch
) -> None:
    """Even a context-only replay rejects any qualified source mutation."""
    snapshots = iter([{"source": "before"}, {"source": "after"}])
    monkeypatch.setattr(replay_module, "qualified_hashes", lambda: next(snapshots))
    monkeypatch.setattr(replay_module.qualified, "main", lambda: None)
    with pytest.raises(ValueError, match="source changed"):
        replay_module.replay(tmp_path / "evidence", tmp_path / "payload", [])


def test_help_preserves_source_context(monkeypatch: pytest.MonkeyPatch) -> None:
    """Help shows both wrapper and original qualified CLI without creating evidence."""
    original = replay_module.qualified.WORK
    monkeypatch.setattr(replay_module.qualified, "main", lambda: None)
    replay_module.main(["--help"])
    assert replay_module.qualified.WORK is original
