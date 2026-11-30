"""Verify a real filtered bundle copy, then atomically promote immutable paths."""

from __future__ import annotations

import json
import os
import subprocess

from movie_checks import sha
from prepare import BASE, WORK


def main() -> None:
    """Promote only complete checksummed payloads that passed geometry checks."""
    bundle = WORK / "publication_pending"
    manifest = json.loads((bundle / "manifest.json").read_text())
    if manifest["actual_initial_frame0based"] != 0 or manifest["true_BGP_backsteps"]:
        raise ValueError("Movie scientific display gate failed")
    root = BASE.parents[4]
    pull = (root / "scripts/pull_nyl12_inspection.sh").read_text()
    start = pull.index(
        '        rsync "${relay_current_rsync_args[@]}"',
        pull.index("for movie_relative in"),
    )
    end = pull.index("        if [[ $dry_run -eq 0 ]]", start)
    command = pull[start:end].replace(
        '"${relay_current_rsync_args[@]}"', "-rt --safe-links --checksum"
    )
    command = command.replace(
        '"$remote:$movie_source/" "$movie_destination/"',
        '"$movie_source/" "$movie_destination/"',
    )
    target_copy = WORK / "actual_uncapped_pull"
    target_copy.mkdir()
    (WORK / "actual_pull_command.sh").write_text(command)
    result = subprocess.run(
        ["bash", "-c", command],
        env=dict(
            os.environ, movie_source=str(bundle), movie_destination=str(target_copy)
        ),
        capture_output=True,
        text=True,
        check=True,
    )
    (WORK / "actual_pull.log").write_text(result.stdout + result.stderr)
    subprocess.run(["sha256sum", "-c", "SHA256SUMS.txt"], cwd=target_copy, check=True)
    if {p.name for p in target_copy.iterdir()} != {p.name for p in bundle.iterdir()}:
        raise ValueError("Maintained pull filters omitted a movie file")
    immutable = (
        BASE / "vmd_progress/verified_canonical174_representative120_20261130_morning"
    )
    if immutable.exists():
        raise FileExistsError(immutable)
    bundle.rename(immutable)
    prior = {}
    for name in ["current", "latest_verified"]:
        pointer = immutable.parent / name
        prior[name] = os.readlink(pointer)
        pending = pointer.with_name(f".{name}_morning_20261130_pending")
        pending.symlink_to(immutable.name)
        os.replace(pending, pointer)
    subprocess.run(["sha256sum", "-c", "SHA256SUMS.txt"], cwd=immutable, check=True)
    receipt = dict(
        accepted=True,
        viewer=str(immutable.parent / "current/view_path.vmd"),
        immutable_bundle=str(immutable),
        prior_symlink_targets=prior,
        manifest_sha256=sha(immutable / "manifest.json"),
        trajectory_sha256=sha(immutable / "path.dcd"),
        checksums_sha256=sha(immutable / "SHA256SUMS.txt"),
        actual_uncapped_pull_verified=True,
        native_jobs_changed=False,
        native_VMD_rendered=False,
    )
    (WORK / "publication_acceptance.json").write_text(
        json.dumps(receipt, indent=2) + "\n"
    )


if __name__ == "__main__":
    main()
