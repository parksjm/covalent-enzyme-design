"""Verify the actual curated six-model transfer rules and payload checksums."""

import hashlib
from pathlib import Path
import shlex
import shutil
import subprocess

import pytest


def test_six_model_inspection_transfer(tmp_path: Path) -> None:
    """Copy every published model/table while excluding large or private data."""
    rsync = shutil.which("rsync")
    if rsync is None:
        pytest.skip("Actual rsync is required for this transfer regression")
    text = Path("scripts/pull_nyl12_inspection.sh").read_text()
    block = text.split("# TS-ensemble six-model pilot:", 1)[1].split(
        "# Additional calibration controls:", 1
    )[0]
    rules = shlex.split(
        block.split('rsync "${vmd_rsync_args[@]}"', 1)[1]
        .split('"$remote:$six_model_source/"', 1)[0]
        .replace("\\\n", "")
    )
    keep = [
        "README.md",
        "inspect_all_models.pml",
        "inspect_all_models.py",
        "final_full_metrics.json",
        "combined_sites48.csv",
        "all_amides.csv",
        "WT/before_biological_Thr233.pdb",
        "WT/after_biological_Thr233.pdb",
        "WT/original_native.cif",
        "WT/mapping.json",
    ]
    reject = [
        "WT/system.prmtop",
        "WT/trajectory.nc",
        "WT/weights.npz",
        "private/sequence.json",
        "columns/receipt.json",
        "WT/__pycache__/cache.py",
    ]
    source = tmp_path / "source"
    for name in keep + reject:
        path = source / name
        path.parent.mkdir(parents=True, exist_ok=True)
        path.write_text(name + "\n")
    manifest = "".join(
        f"{hashlib.sha256((source / name).read_bytes()).hexdigest()}  {name}\n"
        for name in keep
    )
    (source / "MANIFEST.sha256").write_text(manifest)
    target = tmp_path / "laptop"
    subprocess.run([rsync, "-rt", *rules, f"{source}/", f"{target}/"], check=True)
    actual = {str(p.relative_to(target)) for p in target.rglob("*") if p.is_file()}
    assert actual == set(keep) | {"MANIFEST.sha256"}
    for line in (target / "MANIFEST.sha256").read_text().splitlines():
        expected, name = line.split("  ", 1)
        assert hashlib.sha256((target / name).read_bytes()).hexdigest() == expected
