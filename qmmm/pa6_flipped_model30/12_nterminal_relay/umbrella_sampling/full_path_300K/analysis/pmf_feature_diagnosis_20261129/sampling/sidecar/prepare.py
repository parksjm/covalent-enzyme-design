"""Freeze the reviewed collector source/environment and its executable launcher."""

from __future__ import annotations

import hashlib
import json
import logging
import shlex
import shutil
from pathlib import Path

ROOT = Path("/data/jpc/covalent-enzyme-design")
HERE = Path(__file__).resolve().parent
FROZEN = HERE.parents[2] / "refresh_20261129"
CORRECTIVE = HERE.parents[1] / "corrective"


def digest(path: Path) -> str:
    """Return a retained source/input SHA256."""
    return hashlib.sha256(path.read_bytes()).hexdigest()


def main() -> None:
    """Write a unique immutable run package and launch script without launching it."""
    run = HERE / "run_20261129"
    run.mkdir(exist_ok=False)
    for name in ("monitor.py", "collection.py", "checkpoint.py"):
        shutil.copy2(HERE / name, run / name)
    shutil.copy2(
        ROOT / "scripts/record_agent_action.py", run / "record_agent_action.py"
    )
    shutil.copytree(
        ROOT / "src/nyl12_covalent",
        run / "source_snapshot/nyl12_covalent",
        ignore=shutil.ignore_patterns("__pycache__", "*.pyc"),
    )
    tests = run / "test_source"
    tests.mkdir()
    for path in HERE.glob("test_*.py"):
        shutil.copy2(path, tests / path.name)
    helper = (
        FROZEN.parent
        / "fixed_burnin_20261126/projection_sensitivity_20261126/projection.py"
    )
    shutil.copy2(helper, run / "historical_projection_source.py")
    pinned = {str(path): digest(path) for path in run.rglob("*.py")}
    pinned[str(helper)] = digest(helper)
    source_manifest = run / "source_manifest.json"
    source_manifest.write_text(json.dumps(pinned, indent=2) + "\n")
    config = dict(
        frozen=str(FROZEN),
        initial_registry=str(CORRECTIVE / "20_worker_registry_azalea.json"),
        final_registry=str(CORRECTIVE / "24_worker_registry_azalea.json"),
        deadline_hours=72,
        poll_seconds=300,
        frozen_sha256={
            str(FROZEN / name): digest(FROZEN / name)
            for name in ("sources.json", "dataset.npz", "weights.npz", "point.json")
        },
        pinned_source_sha256={**pinned, str(source_manifest): digest(source_manifest)},
        point_requires_registered_workers=24,
        primary_replacement=False,
        baseline_scope="Frozen122histories135200frames; all24registeredpilots at fixedprefix",
    )
    config_path = run / "config.json"
    config_path.write_text(json.dumps(config, indent=2) + "\n")
    command = [
        str(ROOT / ".venv/bin/python"),
        str(ROOT / "scripts/run_nyl12_job.py"),
        "launch",
        "--session",
        "relay_qdel_sidecar_20261129",
        "--output-dir",
        str(run / "job"),
        "--cwd",
        str(ROOT),
    ]
    for path in (
        run / "monitor.py",
        run / "collection.py",
        run / "checkpoint.py",
        config_path,
        source_manifest,
    ):
        command.extend(["--input", str(path)])
    for setting in (
        "OMP_NUM_THREADS=1",
        "OPENBLAS_NUM_THREADS=1",
        "MKL_NUM_THREADS=1",
        "CUDA_VISIBLE_DEVICES=",
        "JAX_PLATFORM_NAME=cpu",
        f"PYTHONPATH={run / 'source_snapshot'}",
    ):
        command.extend(["--env", setting])
    command.extend(
        [
            "--",
            str(ROOT / ".venv/bin/python"),
            str(run / "monitor.py"),
            str(config_path),
        ]
    )
    (HERE / "launch.sh").write_text(
        "#!/bin/bash\nset -euo pipefail\nexec " + shlex.join(command) + "\n"
    )
    logging.info("Prepared source-pinned sidecar: %s", run)


if __name__ == "__main__":
    logging.basicConfig(level=logging.INFO)
    main()
