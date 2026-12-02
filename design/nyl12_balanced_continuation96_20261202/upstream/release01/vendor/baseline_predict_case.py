"""One exact matched native predictor invocation, preserving process/QC separation."""

from __future__ import annotations

from datetime import datetime, timezone
import json
from pathlib import Path
import subprocess
import time
from typing import Any

from campaign_common import digest, environment, journal, require_idle, verify, write

ARMS = ("upstream_server", "lightning_local")
CANDIDATES = ("WT", "relay_prot101_03", "relay_prot101_07")
SEEDS = (2026112801, 2026112802)


def command(
    runtime: dict, source: Path, output: Path, seed: int, arm: str
) -> list[str]:
    """Construct the released common sampling protocol and native provider flag."""
    if arm not in ARMS or seed not in SEEDS:
        raise ValueError("Unreleased arm or seed")
    if output.exists():
        raise FileExistsError("Each prediction requires fresh processed outputs")
    provider = (
        "--use_msa_server" if arm == "upstream_server" else "--use_colabfold_search"
    )
    return [
        runtime["executable"],
        "predict",
        str(source),
        "--model",
        "boltz2",
        "--cache",
        "/data/jpc/code/boltz",
        "--checkpoint",
        runtime["checkpoint"],
        "--step_scale",
        "1.5",
        "--use_potentials",
        "--no_kernels",
        "--recycling_steps",
        "3",
        "--sampling_steps",
        "200",
        "--diffusion_samples",
        "1",
        "--devices",
        "1",
        "--num_workers",
        "0",
        "--output_format",
        "mmcif",
        "--write_full_pae",
        "--write_full_pde",
        provider,
        "--seed",
        str(seed),
        "--out_dir",
        str(output),
    ]


def run(
    config: dict,
    runtime: dict,
    provider: dict,
    candidate: str,
    seed: int,
    arm: str,
    gpu_uuid: str,
) -> dict[str, Any]:
    """Predict once with immutable native provider alignments and full PAE output."""
    if candidate not in CANDIDATES:
        raise ValueError("No candidate expansion allowed")
    verify(config["input_sha256"])
    verify(runtime["input_sha256"])
    verify(provider["input_sha256"])
    source = Path(provider["inputs"][candidate])
    work = Path(config["output"]) / candidate / f"actual_seed_{seed}" / arm
    work.mkdir(parents=True, exist_ok=False)
    argv = command(runtime, source, work / "runs", seed, arm)
    require_idle(gpu_uuid)
    receipt = {
        "candidate": candidate,
        "actual_seed": seed,
        "arm": arm,
        "gpu_uuid": gpu_uuid,
        "command": argv,
        "runtime": runtime,
        "provider_receipt": provider,
        "input_yaml_sha256": digest(source),
        "status": "running",
        "started_utc": datetime.now(timezone.utc).isoformat(),
        "interpretation": "Two-factor workflow comparison; no causal attribution to framework or MSA alone",
    }
    write(work / "native_prediction.json", receipt)
    journal(config, "intent", f"Predict {candidate} seed{seed} {arm}", json.dumps(argv))
    prediction_started = time.monotonic()
    with (work / "prediction.log").open("x") as log:
        result = subprocess.run(
            ["nice", "-n", "10", *argv],
            env=environment(runtime, gpu_uuid),
            stdout=log,
            stderr=subprocess.STDOUT,
            check=False,
        )
    receipt.update(
        prediction_wall_seconds=time.monotonic() - prediction_started,
        exit_status=result.returncode,
        ended_utc=datetime.now(timezone.utc).isoformat(),
        status="prediction_completed"
        if result.returncode == 0
        else "prediction_failed",
    )
    write(work / "native_prediction.json", receipt)
    journal(
        config,
        "outcome",
        f"Predict {candidate} seed{seed} {arm}",
        f"Native exit {result.returncode}",
    )
    if result.returncode:
        raise RuntimeError(f"Native predictor exited {result.returncode}")
    name = source.stem
    prediction = work / "runs" / f"boltz_results_{name}" / "predictions" / name
    cif = prediction / f"{name}_model_0.cif"
    required = [
        cif,
        prediction / f"confidence_{name}_model_0.json",
        prediction / f"plddt_{name}_model_0.npz",
        prediction / f"pae_{name}_model_0.npz",
    ]
    receipt.update(
        prediction_cif=str(cif),
        output_sha256={str(path): digest(path) for path in required},
    )
    write(work / "native_prediction.json", receipt)
    return receipt
