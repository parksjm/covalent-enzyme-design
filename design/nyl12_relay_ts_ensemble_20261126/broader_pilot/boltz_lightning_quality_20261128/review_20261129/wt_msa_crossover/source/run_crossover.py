"""Run the four released WT runtime/provider missing cells, with native QC."""

from __future__ import annotations

import argparse
from datetime import datetime, timezone
import json
import logging
import os
from pathlib import Path
import subprocess
import time
from typing import Any

from assess_case import assess
from campaign_common import digest, environment, journal, require_idle, verify, write
from run_sidecar import score_case
from nyl12_covalent.ipsae2_scoring import require_qualification, verify_runtime


def read(path: str | Path) -> dict[str, Any]:
    """Read an explicit retained JSON contract."""
    return json.loads(Path(path).read_text())


def run(config_path: Path, seed: int) -> None:
    """Execute two fixed WT cases sequentially on their original seed GPU.

    Args:
        config_path: Hash-bound configuration and exact prepared native commands.
        seed: One of the two already released actual prediction seeds.
    """
    config = read(config_path)
    verify(config["input_sha256"])
    main_config = read(config["primary_config"])
    main_config["output"] = str(Path(config["output"]) / "cases")
    gpu = main_config["gpu_by_seed"][str(seed)]
    runtime_ipsae = read(config["ipsae_runtime"])
    verify_runtime(runtime_ipsae)
    require_qualification(read(config["ipsae_qualification"]), runtime_ipsae)
    results = []
    for item in config["cases"]:
        if item["actual_seed"] != seed:
            continue
        label = item["label"]
        work = Path(item["work"])
        journal(
            config,
            "intent",
            f"WT crossover {seed} {label}",
            json.dumps(item["command"]),
        )
        verify(config["input_sha256"])
        runtime = read(item["runtime_receipt"])
        provider = read(item["provider_receipt"])
        verify(runtime["input_sha256"])
        verify(provider["input_sha256"])
        require_idle(gpu)
        work.mkdir(parents=True, exist_ok=False)
        receipt = {
            "candidate": "WT",
            "actual_seed": seed,
            "arm": label,
            "runtime_factor": item["runtime_factor"],
            "msa_factor": item["msa_factor"],
            "gpu_uuid": gpu,
            "command": item["command"],
            "runtime": runtime,
            "provider_receipt": provider,
            "status": "running",
            "input_yaml_sha256": digest(Path(item["command"][2])),
            "started_utc": datetime.now(timezone.utc).isoformat(),
            "interpretation": "WT runtime/provider crossover; all MSA files saved, no search flags or requests",
        }
        write(work / "native_prediction.json", receipt)
        started = time.monotonic()
        with (work / "prediction.log").open("x") as handle:
            process = subprocess.run(
                ["nice", "-n", "10", *item["command"]],
                env=environment(runtime, gpu),
                stdout=handle,
                stderr=subprocess.STDOUT,
                check=False,
            )
        receipt.update(
            exit_status=process.returncode,
            prediction_wall_seconds=time.monotonic() - started,
            ended_utc=datetime.now(timezone.utc).isoformat(),
            status="prediction_completed"
            if process.returncode == 0
            else "prediction_failed",
        )
        write(work / "native_prediction.json", receipt)
        journal(
            config,
            "outcome",
            f"WT crossover prediction {seed} {label}",
            str(process.returncode),
        )
        if process.returncode:
            raise RuntimeError(f"Native crossover failure: {label}")
        stem = Path(item["command"][2]).stem
        output = work / "runs" / f"boltz_results_{stem}" / "predictions" / stem
        cif = output / f"{stem}_model_0.cif"
        files = [
            cif,
            output / f"confidence_{stem}_model_0.json",
            output / f"plddt_{stem}_model_0.npz",
            output / f"pae_{stem}_model_0.npz",
        ]
        receipt.update(
            prediction_cif=str(cif), output_sha256={str(p): digest(p) for p in files}
        )
        write(work / "native_prediction.json", receipt)
        journal(
            config,
            "intent",
            f"Native QC and qualified ipSAE2 {seed} {label}",
            "Original native coordinates, all 48 possibilities, physical gates, fresh native mapping",
        )
        assessment = assess(main_config, receipt, provider, work)
        write(work / "assessment.json", assessment)
        result = score_case(
            work,
            Path(config["output"]) / "scoring" / f"WT_seed_{seed}_{label}",
            Path(config["root"]),
            runtime_ipsae,
        )
        results.append(
            {
                "label": label,
                "seed": seed,
                "assessment": str(work / "assessment.json"),
                "physically_accepted": assessment["physically_accepted"],
                "positive_phi_AB_assigned": assessment["positive_phi_AB_assigned"],
                "ipsae2": result,
            }
        )
        write(work / "result.json", results[-1])
        journal(
            config,
            "outcome",
            f"Native QC and qualified ipSAE2 {seed} {label}",
            json.dumps(results[-1]),
        )
    assert len(results) == 2
    write(
        Path(config["output"]) / "workers" / f"seed_{seed}.json",
        {"status": "terminal", "cases": results},
    )


def main() -> None:
    """Run one fixed seed worker and retain explicit failures."""
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--config", required=True, type=Path)
    parser.add_argument(
        "--seed", required=True, type=int, choices=(2026112801, 2026112802)
    )
    args = parser.parse_args()
    try:
        run(args.config, args.seed)
    except Exception as exc:
        config = read(args.config)
        write(
            Path(config["output"]) / "workers" / f"seed_{args.seed}_failure.json",
            {"status": "failed", "error": str(exc), "type": type(exc).__name__},
        )
        journal(config, "outcome", f"Crossover worker {args.seed} failed", str(exc))
        raise


if __name__ == "__main__":
    logging.basicConfig(level=logging.INFO)
    os.environ["CUDA_VISIBLE_DEVICES"] = ""
    main()
