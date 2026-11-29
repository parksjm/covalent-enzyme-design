"""Two deterministic seed queues, each owning one physical GPU."""

from __future__ import annotations

import argparse
import json
from pathlib import Path
import subprocess
import time
import traceback

from assess_case import assess
from campaign_common import environment, journal, ready, require_idle, verify, write
from predict_case import ARMS, CANDIDATES, SEEDS, run


def local_provider(config: dict, gpu_uuid: str) -> None:
    """Run the native local MSA producer once, serially on worker zero's GPU."""
    receipt = Path(config["providers"]["lightning_local"])
    if receipt.exists():
        ready(receipt)
        return
    runtime = ready(Path(config["runtimes"]["lightning_local"]))
    verify(config["input_sha256"])
    require_idle(gpu_uuid)
    argv = [
        runtime["python"],
        config["local_producer"],
        "--request",
        config["local_request"],
    ]
    journal(config, "intent", "Native local mature-chain MSA batch", json.dumps(argv))
    started = time.monotonic()
    with Path(config["local_log"]).open("x") as log:
        result = subprocess.run(
            argv,
            env=environment(runtime, gpu_uuid),
            stdout=log,
            stderr=subprocess.STDOUT,
            check=False,
        )
    write(
        Path(config["local_process"]),
        {
            "status": "ready" if result.returncode == 0 else "failed",
            "exit_status": result.returncode,
            "command": argv,
            "wall_seconds": time.monotonic() - started,
            "gpu_uuid": gpu_uuid,
            "cache_hit": False,
        },
    )
    journal(
        config,
        "outcome",
        "Native local mature-chain MSA batch",
        f"Exit {result.returncode}",
    )
    if result.returncode:
        raise RuntimeError("Native local MSA batch failed; no provider fallback")
    ready(receipt)


def worker(config_path: Path, seed: int) -> dict:
    """Execute the fixed six independent cases on one allocated seed/GPU queue."""
    config = json.loads(config_path.read_text())
    if seed not in SEEDS:
        raise ValueError("Only the two declared matched seeds are released")
    verify(config["input_sha256"])
    gpu_uuid = config["gpu_by_seed"][str(seed)]
    summary = {"seed": seed, "gpu_uuid": gpu_uuid, "cases": {}, "status": "running"}
    summary_path = Path(config["workers"]) / f"seed_{seed}.json"
    if summary_path.exists():
        raise FileExistsError(summary_path)
    if seed == SEEDS[0]:
        try:
            local_provider(config, gpu_uuid)
        except (OSError, ValueError, RuntimeError, subprocess.SubprocessError) as exc:
            write(
                Path(config["local_process"]), {"status": "failed", "error": str(exc)}
            )
            journal(config, "outcome", "Native local provider failed", str(exc))
    for candidate in CANDIDATES:
        for arm in ARMS:
            identity = f"{candidate}_seed_{seed}_{arm}"
            journal(
                config,
                "intent",
                identity,
                "Fixed matched queue; no additional seeds/method retries",
            )
            started = time.monotonic()
            failure_stage = "prerequisite"
            try:
                runtime = ready(Path(config["runtimes"][arm]))
                runtime["checkpoint"] = config["checkpoint"]
                provider = ready(
                    Path(config["providers"][arm]),
                    failure=Path(config["local_process"])
                    if arm == "lightning_local"
                    else None,
                )
                failure_stage = "native_prediction"
                receipt = run(config, runtime, provider, candidate, seed, arm, gpu_uuid)
                work = Path(config["output"]) / candidate / f"actual_seed_{seed}" / arm
                post_started = time.monotonic()
                failure_stage = "native_assessment"
                result = assess(config, receipt, provider, work)
                result.update(
                    prediction_wall_seconds=receipt["prediction_wall_seconds"],
                    status="assessment_completed",
                    postprocessing_wall_seconds=time.monotonic() - post_started,
                    total_case_wall_seconds=time.monotonic() - started,
                    provider_alignment_cache="native_route_cache_reused_across_seeds",
                    provider_ready_receipt=config["providers"][arm],
                    peak_GPU_memory="not measured; no added monitor",
                )
                write(work / "result.json", result)
            except (
                OSError,
                ValueError,
                RuntimeError,
                KeyError,
                subprocess.SubprocessError,
            ) as exc:
                result = {
                    "candidate": candidate,
                    "actual_seed": seed,
                    "arm": arm,
                    "status": "failed",
                    "failure_stage": failure_stage,
                    "error_type": type(exc).__name__,
                    "error": str(exc),
                    "traceback": traceback.format_exc(),
                    "total_case_wall_seconds": time.monotonic() - started,
                }
                failure = (
                    Path(config["output"])
                    / candidate
                    / f"actual_seed_{seed}"
                    / arm
                    / "case_failure.json"
                )
                write(failure, result)
            summary["cases"][identity] = result
            write(summary_path, summary)
            journal(
                config,
                "outcome",
                identity,
                json.dumps(
                    {
                        key: value
                        for key, value in result.items()
                        if key
                        in (
                            "status",
                            "error",
                            "physically_accepted",
                            "positive_phi_AB_assigned",
                        )
                    }
                ),
            )
    summary["status"] = "terminal"
    summary["failures"] = sum(
        value["status"] == "failed" for value in summary["cases"].values()
    )
    write(summary_path, summary)
    return summary


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("config", type=Path)
    parser.add_argument("--seed", type=int, required=True, choices=SEEDS)
    args = parser.parse_args()
    worker(args.config, args.seed)
