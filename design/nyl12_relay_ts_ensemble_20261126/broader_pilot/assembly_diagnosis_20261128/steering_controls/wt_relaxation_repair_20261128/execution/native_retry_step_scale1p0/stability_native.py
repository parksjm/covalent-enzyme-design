"""Bounded stock Boltz potential controls using unchanged processed inputs."""

from __future__ import annotations

import argparse
from datetime import datetime, timezone
import hashlib
import json
import os
from pathlib import Path
import shutil
import subprocess
from typing import Any

SEEDS = (2026112801, 2026112802)
THREADS = {
    key: "1"
    for key in (
        "OMP_NUM_THREADS",
        "OPENBLAS_NUM_THREADS",
        "MKL_NUM_THREADS",
        "NUMEXPR_NUM_THREADS",
        "VECLIB_MAXIMUM_THREADS",
    )
}


def digest(path: Path) -> str:
    """Return a streamed artifact SHA-256 digest."""
    value = hashlib.sha256()
    with path.open("rb") as handle:
        for block in iter(lambda: handle.read(1024 * 1024), b""):
            value.update(block)
    return value.hexdigest()


def write(path: Path, value: Any) -> None:
    """Write a strict, readable scientific record."""
    path.write_text(json.dumps(value, indent=2, allow_nan=False) + "\n")


def command(
    receipt: dict[str, Any], input_path: Path, output: Path, step_scale: float
) -> list[str]:
    """Change only artifact locations and add the authorized potential flag."""
    if receipt["seed"] not in SEEDS or receipt["candidate"] != "WT":
        raise ValueError("Only the authorized two WT seeds may start")
    if type(step_scale) is not float or step_scale != 1.0:
        raise ValueError("This bounded release requires explicit step_scale=1.0")
    argv = list(receipt["command"])
    if "--step_scale" in argv:
        raise ValueError("Source must preserve historical implicit step_scale")
    if "--use_potentials" in argv or "--override" in argv:
        raise ValueError("Source control must be the unchanged potential-off run")
    if argv[1] != "predict" or argv[argv.index("--seed") + 1] != str(receipt["seed"]):
        raise ValueError("Source command/seed mismatch")
    argv[2] = str(input_path)
    argv[argv.index("--out_dir") + 1] = str(output)
    return [*argv, "--use_potentials", "--step_scale", str(step_scale)]


def followup_gate(rows: list[dict[str, Any]]) -> bool:
    """Require both matched WT assemblies and force gates, plus one positive site."""
    if len(rows) != 2 or {r["seed"] for r in rows} != set(SEEDS):
        raise ValueError("Gate requires exactly the two authorized WT seeds")
    return all(
        r["candidate"] == "WT"
        and r["heavy_pairs_lt_1A"] == 0
        and r["protein_chain_count"] == 8
        and r["protein_graph_connected"]
        and r["native_identity_accepted"]
        and r["force_converged"]
        for r in rows
    ) and any(r["positive_ab_after"] >= 1 for r in rows)


def stage(source: Path, destination: Path, step_scale: float) -> dict[str, Any]:
    """Copy the original YAML, processed tensors and MSA cache without edits."""
    original = json.loads((source / "native_prediction.json").read_text())
    if original["candidate"] != "WT" or original["seed"] not in SEEDS:
        raise ValueError("Unapproved case")
    case = json.loads((source / "case.json").read_text())
    destination.mkdir(parents=True, exist_ok=False)
    input_path = destination / Path(case["input"]).name
    shutil.copy2(case["input"], input_path)
    result_name = "boltz_results_" + input_path.stem
    prior = Path(case["remote_output"]) / result_name
    output = destination / "runs"
    cache_hashes = {}
    for dirname in ("processed", "msa"):
        cached = prior / dirname
        for file in cached.rglob("*"):
            if file.is_file():
                cache_hashes[str(file)] = digest(file)
        shutil.copytree(cached, output / result_name / dirname)
        for file in cached.rglob("*"):
            if (
                file.is_file()
                and digest(output / result_name / dirname / file.relative_to(cached))
                != cache_hashes[str(file)]
            ):
                raise ValueError("Cached tensor/MSA copy differs")
    for filename, expected in original["input_sha256"].items():
        if digest(Path(filename)) != expected:
            raise ValueError(f"Original qualified input changed: {filename}")
    result = {
        "source_case": str(source),
        "case": case,
        "original_receipt": original,
        "command": command(original, input_path, output, step_scale),
        "cache_sha256": cache_hashes,
        "input_sha256": digest(input_path),
        "target_phi_sign": 1,
        "environment_overrides": THREADS,
        "scientific_delta": "Restore historical --use_potentials and explicitly change stock diffusion step_scale from default1.5 to1.0; same200steps,recycles3,no_kernels,singlesample; CPUcaps1",
    }
    write(destination / "control_plan.json", result)
    return result


def run(work: Path, gpu: str) -> None:
    """Run one reviewed staged control once, retaining process evidence."""
    plan = json.loads((work / "control_plan.json").read_text())
    receipt_path = work / "native_prediction.json"
    if receipt_path.exists():
        raise FileExistsError("Preserve previous attempt")
    if (
        plan["command"].count("--step_scale") != 1
        or plan["command"][plan["command"].index("--step_scale") + 1] != "1.0"
    ):
        raise ValueError("Require exactly one declared stock --step_scale1.0")
    original = plan["original_receipt"]
    for filename, expected in original["input_sha256"].items():
        if digest(Path(filename)) != expected:
            raise ValueError(f"Qualified source changed: {filename}")
    staged_input = Path(plan["command"][2])
    if digest(staged_input) != plan["input_sha256"]:
        raise ValueError("Staged YAML changed")
    output = Path(plan["command"][plan["command"].index("--out_dir") + 1])
    source_root = Path(plan["source_case"])
    source_case = json.loads((source_root / "case.json").read_text())
    source_cache_root = Path(source_case["remote_output"])
    for filename, expected in plan["cache_sha256"].items():
        relative = Path(filename).relative_to(source_cache_root)
        if digest(output / relative) != expected:
            raise ValueError("Staged processed tensor/MSA cache changed")
    executable = Path(plan["command"][0])
    checkpoint = Path(plan["command"][plan["command"].index("--checkpoint") + 1])
    if (
        digest(executable) != original["engine_executable_sha256"]
        or digest(checkpoint) != original["checkpoint_sha256"]
    ):
        raise ValueError("Pinned executable/checkpoint changed")
    environment = {**THREADS, "CUDA_VISIBLE_DEVICES": gpu}
    receipt = {
        **original,
        "command": plan["command"],
        "environment_overrides": environment,
        "started_utc": datetime.now(timezone.utc).isoformat(),
        "status": "running",
        "source_control_receipt": str(
            Path(plan["source_case"]) / "native_prediction.json"
        ),
    }
    for key in ("prediction_cif", "prediction_cif_sha256", "ended_utc", "exit_status"):
        receipt.pop(key, None)
    journal = Path(os.environ["NYL12_PROJECT_ROOT"]) / "scripts/record_agent_action.py"
    journal_args = [
        str(journal),
        "--log",
        str(journal.parents[1] / "output_agent_actions/20261021.jsonl"),
        "--agent",
        "design_gpu_preflight",
        "--action",
        f"Potential control {original['case']}",
        "--permission-mode",
        "escalated",
        "--reason",
        "Lead-reviewed bounded WT control",
        "--rollback",
        "Preserve all outputs; never overwrite prior attempts",
    ]
    subprocess.run(["python3", *journal_args, "--phase", "intent"], check=True)
    write(receipt_path, receipt)
    with (work / "native_prediction.log").open("w") as log:
        process = subprocess.run(
            ["nice", "-n", "10", *plan["command"]],
            env={**os.environ, **environment},
            stdout=log,
            stderr=subprocess.STDOUT,
            check=False,
        )
    receipt.update(
        exit_status=process.returncode,
        ended_utc=datetime.now(timezone.utc).isoformat(),
        status="process_completed" if process.returncode == 0 else "failed",
    )
    write(receipt_path, receipt)
    subprocess.run(
        [
            "python3",
            *journal_args,
            "--phase",
            "outcome",
            "--result",
            f"Native exit {process.returncode}",
        ],
        check=True,
    )
    if process.returncode:
        raise RuntimeError("Native control failed; preserve outputs, no new seeds")
    name = Path(plan["command"][2]).stem
    output = Path(plan["command"][plan["command"].index("--out_dir") + 1])
    cif = (
        output / f"boltz_results_{name}" / "predictions" / name / f"{name}_model_0.cif"
    )
    receipt.update(
        prediction_cif=str(cif),
        prediction_cif_sha256=digest(cif),
        status="native_prediction_completed",
    )
    write(receipt_path, receipt)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("work", type=Path)
    parser.add_argument("--gpu", required=True, choices=("0", "1"))
    args = parser.parse_args()
    run(args.work, args.gpu)
