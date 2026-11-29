"""Run a stock fresh-preprocessing control with only its output path changed."""

from __future__ import annotations

import argparse
import hashlib
import json
import os
from pathlib import Path
import subprocess
import sys
from typing import Any


def digest(path: Path) -> str:
    """Hash an explicitly retained artifact."""
    value = hashlib.sha256()
    with path.open("rb") as handle:
        for block in iter(lambda: handle.read(1048576), b""):
            value.update(block)
    return value.hexdigest()


def write(path: Path, value: Any) -> None:
    """Write a strict readable evidence record."""
    path.write_text(json.dumps(value, indent=2, allow_nan=False) + "\n")


def fresh_command(original: list[str], output: Path) -> list[str]:
    """Change exactly one out-dir argument and require a new empty directory."""
    if original.count("--out_dir") != 1:
        raise ValueError("Require exactly one stock out_dir")
    if output.exists() and (not output.is_dir() or any(output.iterdir())):
        raise FileExistsError(
            "Fresh control output must be empty; never copy processed data"
        )
    argv = list(original)
    argv[argv.index("--out_dir") + 1] = str(output)
    return argv


def classify(exit_status: int, qc_exit_status: int | None, qc: dict | None) -> dict:
    """Separate successful prediction from expected chemical QC rejection."""
    if exit_status:
        return {"prediction_completed": False, "chemical_QC_accepted": None}
    if (
        qc is None
        or qc_exit_status not in (0, 2)
        or (qc_exit_status == 0) != qc["accepted"]
    ):
        raise ValueError("Chemical QC process and acceptance receipt disagree")
    return {"prediction_completed": True, "chemical_QC_accepted": qc["accepted"]}


def run(config_path: Path) -> dict:
    """Run one source-pinned predictor, strict QC and CPU feature comparison."""
    config = json.loads(config_path.read_text())
    for name, expected in config["input_sha256"].items():
        if digest(Path(name)) != expected:
            raise ValueError(f"Control source/input changed: {name}")
    work = config_path.parent
    original = json.loads(Path(config["source_receipt"]).read_text())
    output = Path(config["output"])
    argv = fresh_command(original["command"], output)
    output.mkdir(parents=True, exist_ok=True)
    receipt = {
        "source_receipt": config["source_receipt"],
        "candidate": original["candidate"],
        "actual_seed": original["seed"],
        "command": argv,
        "only_algorithm_input_delta": "None; --out_dir only",
        "fresh_output_empty_at_start": True,
        "environment": config["environment"],
        "status": "running",
    }
    write(work / "process_receipt.json", receipt)
    with (work / "prediction.log").open("x") as log:
        process = subprocess.run(
            argv,
            env={**os.environ, **config["environment"]},
            stdout=log,
            stderr=subprocess.STDOUT,
            check=False,
        )
    receipt.update(exit_status=process.returncode, status="process_completed")
    write(work / "process_receipt.json", receipt)
    if process.returncode:
        result = classify(process.returncode, None, None)
    else:
        name = Path(argv[2]).stem
        cif = (
            output
            / f"boltz_results_{name}"
            / "predictions"
            / name
            / f"{name}_model_0.cif"
        )
        receipt.update(prediction_cif=str(cif), prediction_cif_sha256=digest(cif))
        write(work / "process_receipt.json", receipt)
        qc_path = work / "chemical_QC.json"
        with (work / "chemical_QC.log").open("x") as log:
            qc_process = subprocess.run(
                [
                    config["project_python"],
                    config["chemical_gate"],
                    "--input",
                    str(cif),
                    "--output",
                    str(qc_path),
                ],
                env={
                    **os.environ,
                    "CUDA_VISIBLE_DEVICES": "",
                    "OMP_NUM_THREADS": "1",
                    "OPENBLAS_NUM_THREADS": "1",
                    "MKL_NUM_THREADS": "1",
                },
                stdout=log,
                stderr=subprocess.STDOUT,
                check=False,
            )
        result = classify(0, qc_process.returncode, json.loads(qc_path.read_text()))
        comparison = [sys.executable, config["comparison_script"], str(config_path)]
        with (work / "feature_comparison.log").open("x") as log:
            subprocess.run(
                comparison,
                env={**os.environ, "CUDA_VISIBLE_DEVICES": ""},
                stdout=log,
                stderr=subprocess.STDOUT,
                check=True,
            )
    result.update(
        candidate=original["candidate"],
        actual_seed=original["seed"],
        interpretation="Same global seed does not prove identical model initial noise; cache causality unclaimed",
    )
    write(work / "diagnostic_outcome.json", result)
    return result


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("config", type=Path)
    args = parser.parse_args()
    run(args.config)
