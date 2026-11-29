"""Measure bounded native twenty-step throughput for sixteen and twenty-eight jobs."""

from __future__ import annotations

from concurrent.futures import ThreadPoolExecutor
import hashlib
import json
import logging
from pathlib import Path
import re
import subprocess
import time

from nyl12_covalent.dftb_scc_validation import audit_dftb_scc

LOGGER = logging.getLogger(__name__)
BASE = Path(__file__).resolve().parent
ENGINE = "/data/jpc/code/ambertools26/venv/bin/sander"


def run_copy(folder: Path) -> dict:
    """Run one isolated exact-Hamiltonian twenty-step copy."""
    command = [
        ENGINE,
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
        "-inf",
        "mdinfo",
    ]
    started = time.monotonic()
    with (folder / "engine.log").open("w") as stream:
        result = subprocess.run(
            command, cwd=folder, stdout=stream, stderr=stream, check=False
        )
    text = (folder / "run.mdout").read_text()
    completed = bool(re.search(r"NSTEP\s*=\s*20\b", text))
    scc = audit_dftb_scc(text)
    timing = (folder / "mdinfo").read_text()
    interval = re.search(
        r"Average timings for last\s+(\d+) steps:.*?Per Step\(ms\)\s*=\s*([\d.]+)",
        timing,
        re.S,
    )
    if interval is None or int(interval.group(1)) != 10:
        raise ValueError("Missing initialization-excluded last10step timing")
    receipt = {
        "command": command,
        "exit_status": result.returncode,
        "elapsed_seconds": time.monotonic() - started,
        "completed_20_steps": completed,
        "scc": scc,
        "steady_last10_step_ms": float(interval.group(2)),
    }
    (folder / "process.json").write_text(json.dumps(receipt, indent=2) + "\n")
    if result.returncode or not completed or not scc["passed"]:
        raise RuntimeError(f"Benchmark copy failed: {folder}")
    return receipt


def main() -> None:
    """Compare batch throughput after explicit scientific canary acceptance."""
    acceptance = json.loads((BASE / "canary_acceptance.json").read_text())
    if not acceptance["passed"]:
        raise ValueError("Canary gate failed")
    output = BASE / "throughput_benchmark_attempt01"
    output.mkdir()
    source = BASE / "canary_inputs/original"
    mdin = (source / "run.mdin").read_text()
    for key, value in {"nstlim": 20, "ntwx": 20, "ntwr": 20, "ntwf": 20}.items():
        mdin, count = re.subn(rf"\b{key}\s*=\s*\d+", f"{key}={value}", mdin)
        if count != 1:
            raise ValueError(key)
    rows = []
    for count in (16, 28):
        batch = output / f"concurrency_{count}"
        batch.mkdir()
        folders = []
        for index in range(count):
            folder = batch / f"copy_{index + 1:02d}"
            folder.mkdir()
            for name in ("input.ncrst", "umbrella.RST"):
                (folder / name).symlink_to(source / name)
            (folder / "topology.prmtop").symlink_to(
                BASE / "native_inputs/topology.prmtop"
            )
            (folder / "run.mdin").write_text(mdin)
            folders.append(folder)
        started = time.monotonic()
        with ThreadPoolExecutor(max_workers=count) as executor:
            results = list(executor.map(run_copy, folders))
        elapsed = time.monotonic() - started
        row = {
            "concurrency": count,
            "steps_each": 20,
            "batch_wall_seconds": elapsed,
            "total_steps_per_wall_second": 20 * count / elapsed,
            "copies": results,
            "mdin_sha256": hashlib.sha256(mdin.encode()).hexdigest(),
        }
        rows.append(row)
        (output / "progress.json").write_text(json.dumps(rows, indent=2) + "\n")
        LOGGER.info(
            "concurrency=%d wall=%.2fs throughput=%.3fsteps/s",
            count,
            elapsed,
            row["total_steps_per_wall_second"],
        )
    (output / "acceptance.json").write_text(
        json.dumps(
            {
                "passed": True,
                "batches": rows,
                "production_launched": False,
                "sampling_converged": False,
            },
            indent=2,
        )
        + "\n"
    )


if __name__ == "__main__":
    logging.basicConfig(level=logging.INFO)
    main()
