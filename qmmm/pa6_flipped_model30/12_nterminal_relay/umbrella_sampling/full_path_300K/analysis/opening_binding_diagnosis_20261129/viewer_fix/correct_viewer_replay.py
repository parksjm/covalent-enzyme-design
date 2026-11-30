"""Replay the qualified correction with separate, fresh evidence and output paths."""

from __future__ import annotations

import argparse
from contextlib import contextmanager
from dataclasses import dataclass
import json
from pathlib import Path
import sys
from typing import Iterator, Sequence

import correct_viewer as qualified
from movie_checks import sha

SOURCE_DIR = Path(__file__).resolve().parent
SOURCE_ASSETS = frozenset({"reference_manifest.json", "test_neb_us_movie_loading.py"})
EVIDENCE_ASSETS = frozenset(
    {
        "bound_fixture.log",
        "all_samples_fixture.log",
        "standalone_pull_check",
        "actual_pull_filter_test.log",
        "preparation_acceptance.json",
    }
)
QUALIFIED_FILES = (
    "correct_viewer.py",
    "movie_checks.py",
    "ordering.py",
    "test_neb_us_movie_loading.py",
    "reference_manifest.json",
)


@dataclass(frozen=True)
class ReplayPaths:
    """Route the qualified algorithm's known paths to source or evidence."""

    source: Path
    evidence: Path

    def __truediv__(self, filename: str) -> Path:
        """Resolve an explicitly qualified asset; reject unknown path requests."""
        if filename in SOURCE_ASSETS:
            return self.source / filename
        if filename in EVIDENCE_ASSETS:
            return self.evidence / filename
        raise ValueError(f"Unqualified replay path requested: {filename}")


def qualified_hashes() -> dict[str, str]:
    """Return exact identities of the unmodified qualified source closure."""
    return {name: sha(SOURCE_DIR / name) for name in QUALIFIED_FILES}


@contextmanager
def replay_context(evidence: Path, arguments: list[str]) -> Iterator[None]:
    """Temporarily direct qualified evidence writes without relocating source."""
    original_work = qualified.WORK
    original_argv = sys.argv
    qualified.WORK = ReplayPaths(SOURCE_DIR, evidence)
    sys.argv = [str(SOURCE_DIR / "correct_viewer.py"), *arguments]
    try:
        yield
    finally:
        qualified.WORK = original_work
        sys.argv = original_argv


def replay(evidence: Path, output: Path, arguments: list[str]) -> None:
    """Run the unchanged qualified CLI in distinct, newly created evidence paths."""
    if not evidence.is_absolute() or not output.is_absolute():
        raise ValueError("Evidence and output directories must be absolute paths")
    evidence, output = evidence.resolve(), output.resolve()
    if evidence.exists() or output.exists():
        raise FileExistsError("Evidence and output directories must both be NEW")
    if evidence.is_relative_to(output) or output.is_relative_to(evidence):
        raise ValueError("Evidence and output directories must not overlap")
    before = qualified_hashes()
    evidence.mkdir(parents=True)
    context = dict(
        qualified_source_directory=str(SOURCE_DIR),
        evidence_directory=str(evidence),
        output_directory=str(output),
        qualified_source_sha256=before,
        transformation="unchanged qualified.correct_viewer.main/prepare",
    )
    (evidence / "replay_context.json").write_text(json.dumps(context, indent=2) + "\n")
    with replay_context(evidence, [*arguments, "--output-directory", str(output)]):
        qualified.main()
    if qualified_hashes() != before:
        raise ValueError("Qualified source changed during replay")


def main(argv: Sequence[str] | None = None) -> None:
    """Run explicit approved replay; this wrapper never promotes current pointers."""
    arguments = list(sys.argv[1:] if argv is None else argv)
    parser = argparse.ArgumentParser(description=__doc__, add_help=False)
    parser.add_argument(
        "--evidence-directory",
        type=Path,
        required=True,
        help="NEW absolute directory, separate from output and qualified source",
    )
    parser.add_argument(
        "--output-directory",
        type=Path,
        required=True,
        help="NEW absolute payload directory; never promoted automatically",
    )
    if "--help" in arguments or "-h" in arguments:
        parser.print_help()
        with replay_context(SOURCE_DIR, ["--help"]):
            qualified.main()
        return
    args, remaining = parser.parse_known_args(arguments)
    replay(args.evidence_directory, args.output_directory, remaining)


if __name__ == "__main__":
    main()
