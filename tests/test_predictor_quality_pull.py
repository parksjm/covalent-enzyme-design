"""Exercise the actual canonical-quality pull block with local SSH transport."""

from __future__ import annotations

import hashlib
import os
from pathlib import Path
import shlex
import shutil
import subprocess

import pytest


def _fixture(tmp_path: Path, dry_run: bool) -> tuple[Path, Path, Path, dict]:
    """Build a small checksummed publication and execute production shell rules."""
    rsync = shutil.which("rsync")
    if rsync is None:
        pytest.skip("Actual rsync is required")
    text = Path("scripts/pull_nyl12_inspection.sh").read_text()
    marker = "# Matched predictor-quality controls:"
    block = (
        marker
        + text.split(marker, 1)[1].split(
            "# End matched predictor-quality controls.", 1
        )[0]
    )
    source = tmp_path / "source"
    destination = tmp_path / "laptop"
    relative = Path(
        "design/nyl12_relay_ts_ensemble_20261126/broader_pilot/"
        "boltz_lightning_quality_20261128/review_20261129"
    )
    review = source / relative
    bundle = review / "canonical_models"
    case = bundle / "WT_server_seed01"
    case.mkdir(parents=True)
    names = [
        "README.md",
        "WT_server_seed01/canonical_precursor.cif",
        "WT_server_seed01/canonical_mature_local.pdb",
        "WT_server_seed01/atom_map.json",
    ]
    for name in names:
        (bundle / name).write_text("canonical payload: " + name)
    (bundle / "MANIFEST.sha256").write_text(
        "".join(
            f"{hashlib.sha256((bundle / name).read_bytes()).hexdigest()}  {name}\n"
            for name in names
        )
    )
    for name in ["comparison.md", "models.csv", "sites.csv", "summary.json"]:
        (review / name).write_text(name)
    (review / "private.json").write_text("excluded")
    native = review / "wt_msa_crossover" / "native.cif"
    native.parent.mkdir()
    native.write_text("excluded uncurated prediction")
    (native.parent / "partial_review.md").write_text("crossover comparison")
    binary = tmp_path / "bin"
    binary.mkdir()
    (binary / "ssh").write_text('#!/usr/bin/env bash\nshift\nexec "$@"\n')
    (binary / "rsync").write_text(
        '#!/usr/bin/env bash\nargs=()\nfor arg in "$@"; do '
        'args+=("${arg#mock:}"); done\nexec "$REAL_RSYNC" "${args[@]}"\n'
    )
    for path in binary.iterdir():
        path.chmod(0o755)
    options = text.split("relay_current_rsync_args=(", 1)[1].split(")", 1)[0]
    script = tmp_path / "pull.sh"
    script.write_text(
        "set -euo pipefail\n"
        f"destination={shlex.quote(str(destination))}\n"
        f"remote=mock\ndry_run={int(dry_run)}\n"
        f"relay_current_rsync_args=({options})\n"
        "if [[ $dry_run -eq 1 ]]; then relay_current_rsync_args+=(--dry-run); fi\n"
        "checksum=(sha256sum -c)\n"
        + block.replace("/data/jpc/covalent-enzyme-design", str(source))
    )
    environment = {
        **os.environ,
        "PATH": str(binary) + os.pathsep + os.environ["PATH"],
        "REAL_RSYNC": rsync,
    }
    return script, bundle, destination / relative, environment


@pytest.mark.parametrize("dry_run", [False, True])
def test_complete_canonical_bundle_and_tables(tmp_path: Path, dry_run: bool) -> None:
    """Transfer every manifested file, preserve dry-run and exclude native trees."""
    script, source, target, environment = _fixture(tmp_path, dry_run)
    subprocess.run(
        ["bash", str(script)], env=environment, check=True, capture_output=True
    )
    if dry_run:
        assert not target.exists()
        return
    assert (target / "canonical_models/MANIFEST.sha256").is_file()
    assert (target / "canonical_models/WT_server_seed01/atom_map.json").is_file()
    assert (target / "models.csv").is_file()
    assert not (target / "private.json").exists()
    assert (target / "wt_msa_crossover/partial_review.md").is_file()
    assert not (target / "wt_msa_crossover/native.cif").exists()
    original = source / "WT_server_seed01/canonical_precursor.cif"
    local = target / "canonical_models/WT_server_seed01/canonical_precursor.cif"
    local.write_bytes(b"X" * original.stat().st_size)
    os.utime(local, ns=(original.stat().st_atime_ns, original.stat().st_mtime_ns))
    subprocess.run(
        ["bash", str(script)], env=environment, check=True, capture_output=True
    )
    assert local.read_bytes() == original.read_bytes()


def test_corrupt_publication_fails_checksum(tmp_path: Path) -> None:
    """Do not report a successful pull when the publication payload changed."""
    script, source, _, environment = _fixture(tmp_path, False)
    (source / "WT_server_seed01/atom_map.json").write_text("corrupt")
    result = subprocess.run(
        ["bash", str(script)],
        env=environment,
        capture_output=True,
        text=True,
        check=False,
    )
    assert result.returncode != 0
    assert "FAILED" in result.stdout + result.stderr
