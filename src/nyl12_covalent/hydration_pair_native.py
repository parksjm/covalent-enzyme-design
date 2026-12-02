"""Pinned native execution and journal support for matched hydration."""

from __future__ import annotations

from datetime import datetime, timezone
import importlib.metadata
import json
import os
from pathlib import Path
import shutil
import subprocess
import sys
import time


from .deacylation_hydration import digest, write_json

ENVIRONMENT = dict(
    AMBERHOME="/data/jpc/code/ambertools26/venv",
    LD_LIBRARY_PATH="/data/jpc/code/ambertools26/venv/lib",
    OMP_NUM_THREADS="1",
    OPENBLAS_NUM_THREADS="1",
    MKL_NUM_THREADS="1",
    PYTHONDONTWRITEBYTECODE="1",
    CUDA_VISIBLE_DEVICES="",
)


def journal(root: Path, phase: str, action: str, files: tuple[Path, ...] = ()) -> None:
    """Append a required execution record before allowing dependent mutation."""
    command = [
        sys.executable,
        str(root / "record_agent_action.py"),
        "--log",
        str(root / "actions.jsonl"),
        "--agent",
        "hydration_product_pair",
        "--phase",
        phase,
        "--action",
        action,
        "--permission-mode",
        "escalated",
        "--reason",
        "PI-authorized four matched hydration replicas; lead chemistry approved",
        "--rollback",
        "Preserve attempt and original inputs; stop only verified new worker",
    ]
    for path in files:
        command.extend(["--file", str(path)])
    subprocess.run(command, check=True)


def verify_release(root: Path) -> dict:
    """Fail before native execution if source, inputs, engine or parameters change."""
    manifest = json.loads((root / "manifest.json").read_text())
    for table in (manifest["source_sha256"], manifest["input_sha256"]):
        for name, expected in table.items():
            if digest(root / name) != expected:
                raise ValueError(f"Frozen release changed: {name}")
    engine = manifest["engine"]
    if digest(Path(engine["path"])) != engine["sha256"]:
        raise ValueError("Qualified native engine changed")
    for name, expected in manifest["parameters"].items():
        if digest(Path(name)) != expected:
            raise ValueError(f"Qualified DFTB parameters changed: {name}")
    versions = {
        name: importlib.metadata.version(name) for name in ("numpy", "ParmEd", "scipy")
    }
    if versions != {"numpy": "1.26.4", "ParmEd": "4.3.0", "scipy": "1.17.1"}:
        raise ValueError("Qualified native preparation dependencies changed")
    return dict(
        manifest=manifest,
        python=sys.executable,
        versions=versions,
        engine_sha256=engine["sha256"],
        environment=ENVIRONMENT,
    )


def execute(
    root: Path,
    branch: Path,
    name: str,
    start: Path,
    topology: Path,
    deadline: float,
    alternate: bool = False,
) -> Path:
    """Run one relative-filename native stage and retain process provenance."""
    journal(
        root,
        "intent",
        f"Run {branch.name}/{name}; alternate_ledger={alternate}",
        (start, topology),
    )
    folder = branch / name
    folder.mkdir()
    configuration = json.loads((branch / "config.json").read_text())
    shutil.copy2(branch / configuration["stage_input_files"][name], folder / "run.mdin")
    shutil.copy2(start, folder / "input.ncrst")
    shutil.copy2(topology, folder / "system.prmtop")
    manifest = json.loads((root / "manifest.json").read_text())
    argv = [
        manifest["engine"]["path"],
        "-O",
        "-i",
        "run.mdin",
        "-p",
        "system.prmtop",
        "-c",
        "input.ncrst",
        "-o",
        "run.mdout",
        "-r",
        "restart.ncrst",
        "-x",
        "trajectory.nc",
        "-frc",
        "forces.nc",
        "-inf",
        "mdinfo",
    ]
    if any(len(value.encode()) >= 256 for value in argv[3::2]):
        raise ValueError("Native filename exceeds safe length")
    process = dict(
        status="running",
        command=argv,
        cwd=str(folder),
        started_utc=datetime.now(timezone.utc).isoformat(),
        input_sha256={p.name: digest(p) for p in folder.iterdir() if p.is_file()},
        environment=ENVIRONMENT,
        affinity=sorted(os.sched_getaffinity(0)),
    )
    write_json(folder / "process.json", process)
    try:
        with (folder / "engine.log").open("x") as log:
            native = subprocess.Popen(
                argv,
                cwd=folder,
                env=dict(os.environ, **ENVIRONMENT),
                stdout=log,
                stderr=subprocess.STDOUT,
            )
            process["native_pid"] = native.pid
            write_json(folder / "process.json", process)
            result = native.wait(timeout=max(1, deadline - time.monotonic()))
        process.update(
            status="completed" if result == 0 else "failed", exit_code=result
        )
        if result != 0:
            raise RuntimeError(f"Native {name} exit {result}")
    except subprocess.TimeoutExpired:
        native.terminate()
        try:
            native.wait(timeout=30)
        except subprocess.TimeoutExpired:
            native.kill()
            native.wait()
        process.update(status="timed_out", exit_code=native.returncode)
        raise
    finally:
        process["ended_utc"] = datetime.now(timezone.utc).isoformat()
        write_json(folder / "process.json", process)
        journal(
            root,
            "outcome",
            f"{branch.name}/{name} native process {process['status']}; scientific acceptance pending",
            (folder / "process.json",),
        )
    return folder
