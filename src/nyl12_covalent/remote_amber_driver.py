"""Execute one immutable prepared Amber minimization inside an Azalea tmux job."""

from __future__ import annotations

import argparse
from datetime import datetime, timezone
import hashlib
import json
import os
from pathlib import Path
import signal
import socket
import subprocess
import time
from typing import Any


def digest(path: Path) -> str:
    """Return an input/output SHA-256 digest."""
    return hashlib.sha256(path.read_bytes()).hexdigest()


def publish(path: Path, value: dict[str, Any]) -> None:
    """Atomically publish a process record."""
    temporary = path.with_suffix(".tmp")
    temporary.write_text(json.dumps(value, indent=2, allow_nan=False) + "\n")
    os.replace(temporary, path)


def execute(config: dict[str, Any], config_path: Path) -> dict[str, Any]:
    """Validate and run exactly one host-qualified prepared minimization.

    Args:
        config: Explicit host, executable, GPU, relative argv and immutable pins.
        config_path: Retained exact configuration artifact.

    Returns:
        Terminal process record with native output hashes and actual engine.
    """
    if socket.gethostname() != config["hostname"]:
        raise ValueError("Remote Amber host identity differs")
    base = Path(config["base"])
    work = base / "minimization"
    for raw, expected in config["input_sha256"].items():
        if digest(Path(raw)) != expected:
            raise ValueError(f"Remote input/source changed: {raw}")
    argv = config["argv"]
    if argv[0] != config["engine"] or digest(Path(argv[0])) != config["engine_sha256"]:
        raise ValueError("Remote host-specific engine differs")
    if not config["gpu_uuid"].startswith("GPU-"):
        raise ValueError("Explicit physical GPU UUID required")
    if any(len(os.fsencode(arg)) >= 256 for arg in argv[1:] if not arg.startswith("-")):
        raise ValueError("Amber filename exceeds native limit")
    state: dict[str, Any] = {
        "status": "running",
        "started_utc": datetime.now(timezone.utc).isoformat(),
        "hostname": socket.gethostname(),
        "argv": argv,
        "engine_sha256": config["engine_sha256"],
        "gpu_uuid": config["gpu_uuid"],
        "config_sha256": digest(config_path),
        "returncode": None,
    }
    publish(base / "status.json", state)
    env = {
        **os.environ,
        **config["environment"],
        "CUDA_VISIBLE_DEVICES": config["gpu_uuid"],
    }
    timeout = float(config["timeout_seconds"])
    if "finish_deadline_unix" in config:
        timeout = min(timeout, float(config["finish_deadline_unix"]) - time.time())
    if timeout <= 0:
        state.update(
            status="budget_expired_before_engine",
            returncode=124,
            output_sha256={},
            ended_utc=datetime.now(timezone.utc).isoformat(),
        )
        publish(base / "status.json", state)
        return state
    with (work / "engine.log").open("xb") as output:
        child = subprocess.Popen(
            argv,
            cwd=work,
            env=env,
            stdout=output,
            stderr=subprocess.STDOUT,
            start_new_session=True,
        )
        state["engine_pid"] = child.pid
        publish(base / "status.json", state)
        try:
            code = child.wait(timeout=timeout)
        except subprocess.TimeoutExpired:
            os.killpg(child.pid, signal.SIGTERM)
            try:
                child.wait(timeout=10)
            except subprocess.TimeoutExpired:
                os.killpg(child.pid, signal.SIGKILL)
                child.wait()
            code = 124
    state.update(
        status="completed" if code == 0 else "failed",
        returncode=code,
        ended_utc=datetime.now(timezone.utc).isoformat(),
        output_sha256={
            p.name: digest(p)
            for p in work.iterdir()
            if p.is_file() and p.name != "min.in"
        },
    )
    publish(base / "status.json", state)
    return state


def main() -> None:
    """Execute the retained JSON configuration; native failure exits nonzero."""
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--config", required=True, type=Path)
    args = parser.parse_args()
    config = json.loads(args.config.read_text())
    try:
        result = execute(config, args.config)
    except Exception as exc:
        publish(
            Path(config["base"]) / "status.json",
            {
                "status": "failed",
                "returncode": 125,
                "error": f"{type(exc).__name__}: {exc}",
                "output_sha256": {},
                "ended_utc": datetime.now(timezone.utc).isoformat(),
            },
        )
        raise
    raise SystemExit(result["returncode"])


if __name__ == "__main__":
    main()
