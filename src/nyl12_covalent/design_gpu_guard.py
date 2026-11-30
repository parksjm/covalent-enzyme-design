"""Audit a named CUDA device without depending on NVML."""

from __future__ import annotations

import argparse
from datetime import datetime, timezone
import hashlib
import json
import os
from pathlib import Path
import socket
import subprocess
import sys
from typing import Any


def device_minor(gpu: str, proc: Path) -> int:
    """Resolve one physical UUID against the kernel driver's device inventory."""
    matches = []
    for path in proc.glob("*/information"):
        fields = dict(
            line.split(":", 1) for line in path.read_text().splitlines() if ":" in line
        )
        fields = {key.strip(): value.strip() for key, value in fields.items()}
        if fields.get("GPU UUID") == gpu:
            matches.append(int(fields["Device Minor"]))
    if len(matches) != 1:
        raise ValueError(f"Expected one kernel device for {gpu}; found {matches}")
    return matches[0]


def probe(gpu: str, minimum_free_bytes: int) -> dict[str, Any]:
    """Verify kernel UUID, no device holders and actual CUDA allocation/memory.

    Run this function using the exact qualified predictor Python interpreter.
    It does not import NVML, change drivers or terminate another process.

    Args:
        gpu: Explicit physical GPU UUID, also required in CUDA_VISIBLE_DEVICES.
        minimum_free_bytes: Explicit campaign memory acceptance threshold.

    Returns:
        Timestamped kernel, process, runtime and CUDA acceptance evidence.
    """
    if not gpu.startswith("GPU-") or os.environ["CUDA_VISIBLE_DEVICES"] != gpu:
        raise ValueError("Explicit matching physical CUDA UUID required")
    if minimum_free_bytes <= 0:
        raise ValueError("Positive explicit memory threshold required")
    minor = device_minor(gpu, Path("/proc/driver/nvidia/gpus"))
    process = subprocess.run(
        ["fuser", f"/dev/nvidia{minor}"], capture_output=True, text=True, check=False
    )
    if process.returncode not in (0, 1):
        raise RuntimeError(f"fuser failed: {process.stderr}")
    holders = [int(value) for value in process.stdout.split()]
    result: dict[str, Any] = {
        "observed_utc": datetime.now(timezone.utc).isoformat(),
        "hostname": socket.gethostname(),
        "gpu_uuid": gpu,
        "minor": minor,
        "holders": holders,
        "fuser_returncode": process.returncode,
        "minimum_free_bytes": minimum_free_bytes,
        "accepted": False,
    }
    if holders:
        result["reason"] = "device_has_existing_processes"
        return result
    import torch

    if torch.cuda.device_count() != 1:
        raise ValueError("UUID-filtered runtime must expose exactly one CUDA device")
    tensor = torch.zeros(1, device="cuda:0")
    torch.cuda.synchronize()
    free, total = torch.cuda.mem_get_info(0)
    origin = Path(torch.__file__).resolve()
    result.update(
        torch_version=torch.__version__,
        torch_origin=str(origin),
        torch_origin_sha256=hashlib.sha256(origin.read_bytes()).hexdigest(),
        cuda_runtime=torch.version.cuda,
        allocation_verified=tensor.item() == 0,
        free_bytes=free,
        total_bytes=total,
        accepted=free >= minimum_free_bytes,
    )
    return result


def require_idle(spec: dict[str, Any], gpu: str) -> dict[str, Any]:
    """Run an explicitly pinned qualified-runtime probe and check its identity.

    Args:
        spec: Probe argv, source hashes, hostname and qualified Torch identity.
        gpu: Physical UUID to substitute for an exact ``{gpu}`` argv token.

    Returns:
        Accepted probe receipt; busy devices raise an explicit resource error.
    """
    transport = spec.get("transport", "local")
    if transport not in {"local", "ssh"}:
        raise ValueError("Explicit local or ssh GPU probe transport required")
    launch_host = spec["launch_hostname"] if transport == "ssh" else spec["hostname"]
    if launch_host != socket.gethostname():
        raise ValueError("GPU qualification belongs to another host")
    if not spec["input_sha256"] or not spec["command"]:
        raise ValueError(
            "Explicit pinned GPU probe source closure and command required"
        )
    for raw, expected in spec["input_sha256"].items():
        if hashlib.sha256(Path(raw).read_bytes()).hexdigest() != expected:
            raise ValueError(f"GPU probe source changed: {raw}")
    argv = [gpu if value == "{gpu}" else value for value in spec["command"]]
    result = subprocess.run(
        argv,
        env={**os.environ, "CUDA_VISIBLE_DEVICES": gpu},
        check=True,
        capture_output=True,
        text=True,
        timeout=60,
    )
    receipt = json.loads(result.stdout)
    for key, expected in {
        "gpu_uuid": gpu,
        "hostname": spec["hostname"],
    }.items():
        if receipt.get(key) != expected:
            raise ValueError(f"GPU resource probe identity differs: {key}")
    if receipt["accepted"] is not True or receipt["holders"]:
        raise RuntimeError("Assigned GPU is not accepted as idle")
    for key in ("torch_origin", "torch_origin_sha256"):
        if receipt[key] != spec[key]:
            raise ValueError(f"GPU resource probe identity differs: {key}")
    return receipt


def main() -> None:
    """Print a single JSON guard result; unexpected probe failures exit nonzero."""
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--gpu", required=True)
    parser.add_argument("--minimum-free-bytes", type=int)
    parser.add_argument("--execute-config", type=Path)
    args = parser.parse_args()
    if args.execute_config is not None:
        config = json.loads(args.execute_config.read_text())
        receipt = require_idle(config["gpu_runtime"], args.gpu)
        with Path(config["resource_receipt"]).open("x") as stream:
            json.dump(receipt, stream, indent=2, allow_nan=False)
            stream.write("\n")
        subprocess.run(
            config["command"],
            cwd=config["cwd"],
            env={
                **os.environ,
                **config["environment"],
                "CUDA_VISIBLE_DEVICES": args.gpu,
            },
            check=True,
        )
        return
    if args.minimum_free_bytes is None:
        raise ValueError("A probe requires explicit --minimum-free-bytes")
    sys.stdout.write(
        json.dumps(probe(args.gpu, args.minimum_free_bytes), allow_nan=False) + "\n"
    )


if __name__ == "__main__":
    main()
