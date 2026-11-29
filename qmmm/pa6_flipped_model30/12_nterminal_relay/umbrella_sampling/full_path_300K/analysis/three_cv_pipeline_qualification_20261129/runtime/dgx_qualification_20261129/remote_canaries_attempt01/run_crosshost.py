"""Run immutable zero-step crosshost Hamiltonian evaluations."""

from __future__ import annotations

import hashlib
import json
import logging
import os
from pathlib import Path
import subprocess
import sys
import time

LOGGER = logging.getLogger(__name__)


def digest(path: Path) -> str:
    """Return file SHA256."""
    return hashlib.sha256(path.read_bytes()).hexdigest()


def main() -> None:
    """Validate runtime identity and run exact four native inputs."""
    base = Path(__file__).resolve().parent
    expected = json.loads((base / "runtime_expected_sha256.json").read_text())
    actual = {name: digest(Path(name)) for name in expected}
    if actual != expected:
        raise ValueError("Runtime executable/parameter identity mismatch")
    (base / "runtime_actual_sha256.json").write_text(
        json.dumps(actual, indent=2) + "\n"
    )
    engine = "/home/jpc/code/ambertools26_joint_20261129/venv/bin/sander"
    libraries = subprocess.check_output(["ldd", engine], text=True)
    (base / "resolved_libraries.txt").write_text(libraries)
    if "not found" in libraries:
        raise RuntimeError("Unresolved native library")
    result = base / "native_outputs_attempt01"
    result.mkdir()
    for label in ("original_biased", "original_zero", "late_biased", "late_zero"):
        stat = os.statvfs(str(base))
        if stat.f_bavail * stat.f_frsize < 15_000_000_000:
            raise RuntimeError("Disk reserve below15GB")
        target = result / label
        target.mkdir()
        source = base / "native_inputs" / label
        for name in ("input.ncrst", "run.mdin", "umbrella.RST"):
            (target / name).symlink_to(source / name)
        (target / "topology.prmtop").symlink_to(base / "native_inputs/topology.prmtop")
        command = [
            engine,
            "-O",
            "-i",
            "run.mdin",
            "-p",
            "topology.prmtop",
            "-c",
            "input.ncrst",
            "-o",
            "run.mdout",
            "-r",
            "restart.ncrst",
            "-x",
            "coordinates.nc",
            "-frc",
            "forces.nc",
            "-inf",
            "mdinfo",
        ]
        if any(len(value.encode()) >= 256 for value in command[2:]):
            raise ValueError("Amber filename argument exceeds limit")
        started = time.time()
        with (target / "engine.log").open("w") as log:
            process = subprocess.run(
                command, cwd=target, stdout=log, stderr=log, check=False
            )
        receipt = {
            "command": command,
            "exit_status": process.returncode,
            "integration_steps": 0,
            "elapsed_seconds": time.time() - started,
            "inputs_sha256": {
                name: digest(target / name)
                for name in (
                    "input.ncrst",
                    "run.mdin",
                    "umbrella.RST",
                    "topology.prmtop",
                )
            },
        }
        (target / "process.json").write_text(json.dumps(receipt, indent=2) + "\n")
        LOGGER.info("%s process exit=%s", label, process.returncode)
        if process.returncode:
            raise RuntimeError(f"Native probe failed: {label}")
    versions = subprocess.check_output(
        [
            sys.executable,
            "-c",
            "import numpy,scipy,parmed,MDAnalysis; print(numpy.__version__,scipy.__version__,parmed.__version__,MDAnalysis.__version__)",
        ],
        text=True,
    )
    (base / "python_versions.txt").write_text(versions)
    (base / "environment.json").write_text(
        json.dumps(
            {
                key: os.environ[key]
                for key in (
                    "AMBERHOME",
                    "LD_LIBRARY_PATH",
                    "OMP_NUM_THREADS",
                    "OPENBLAS_NUM_THREADS",
                    "MKL_NUM_THREADS",
                )
            },
            indent=2,
        )
        + "\n"
    )


if __name__ == "__main__":
    logging.basicConfig(level=logging.INFO)
    main()
