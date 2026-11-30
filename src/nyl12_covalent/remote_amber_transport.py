"""Transport prepared minimization only; preserve qualified Amber chemistry code."""

from __future__ import annotations

import hashlib
import importlib.util
import json
from pathlib import Path
import shlex
import subprocess
import time
from typing import Any

from nyl12_covalent.amber_relative_paths import relative_amber_argv


def digest(path: Path) -> str:
    """Return the SHA-256 of an explicitly retained artifact."""
    return hashlib.sha256(path.read_bytes()).hexdigest()


def ssh(
    spec: dict[str, Any], args: list[str], *, check: bool = True
) -> subprocess.CompletedProcess[str]:
    """Run a shell-quoted, noninteractive command on the explicitly allowed host."""
    if spec["host"] != "azalea":
        raise ValueError("This qualified transport is Azalea-only")
    return subprocess.run(
        [
            "ssh",
            "-o",
            "BatchMode=yes",
            "-o",
            "ConnectTimeout=15",
            "-i",
            spec["key"],
            spec["host"],
            shlex.join(args),
        ],
        check=check,
        capture_output=True,
        text=True,
        timeout=60,
    )


def copy(spec: dict[str, Any], source: str, destination: str) -> None:
    """Copy exact artifacts without deletion or exclusion rules."""
    command = shlex.join(["ssh", "-o", "BatchMode=yes", "-i", spec["key"]])
    subprocess.run(
        ["rsync", "-rt", "-e", command, source, destination], check=True, timeout=120
    )


def run_remote(
    spec: dict[str, Any],
    argv: list[str],
    cwd: Path,
    log: Path,
    command_log: Path,
    events: list[dict[str, Any]],
) -> subprocess.CompletedProcess[bytes]:
    """Run the same prepared MDIN/topology/restart on qualified remote hardware.

    Args:
        spec: Explicit remote host/GPU/engine/source and environment manifest.
        argv: Original qualified local minimizer argument vector.
        cwd: Existing local minimization working directory.
        log: Local orchestration log path.
        command_log: Append-only native command provenance path.
        events: Existing qualified minimizer event list.

    Returns:
        A native-like completed process after verified output transfer.
    """
    base = Path(spec["base"])
    if not base.is_absolute() or not str(base).startswith(
        "/data/jpc/covalent-enzyme-design/design/nyl12_tail_pilot_20261129/"
    ):
        raise ValueError("Remote output outside approved new pilot")
    if ssh(spec, ["test", "-e", str(base)], check=False).returncode == 0:
        raise FileExistsError(f"Remote attempt already exists: {base}")
    driver = Path(spec["driver"])
    if digest(driver) != spec["driver_sha256"]:
        raise ValueError("Remote driver source changed")
    short = relative_amber_argv(argv, cwd)
    short[0] = spec["engine"]
    ssh(spec, ["mkdir", "-p", str(base / "system"), str(base / "minimization")])
    inputs = {
        base / "system/complex.prmtop": cwd.parent / "system/complex.prmtop",
        base / "system/complex.rst7": cwd.parent / "system/complex.rst7",
        base / "minimization/min.in": cwd / "min.in",
        base / "remote_amber_driver.py": driver,
    }
    for target, source in inputs.items():
        copy(spec, str(source), f"{spec['host']}:{target}")
    remote_config = {
        "hostname": "azalea",
        "base": str(base),
        "argv": short,
        "engine": spec["engine"],
        "engine_sha256": spec["engine_sha256"],
        "gpu_uuid": spec["gpu_uuid"],
        "environment": spec["environment"],
        "timeout_seconds": spec["timeout_seconds"],
        "input_sha256": {str(p): digest(q) for p, q in inputs.items()},
    }
    if "finish_deadline_unix" in spec:
        remote_config["finish_deadline_unix"] = spec["finish_deadline_unix"]
    local_config = cwd / "remote_config.json"
    local_config.write_text(json.dumps(remote_config, indent=2) + "\n")
    copy(spec, str(local_config), f"{spec['host']}:{base / 'config.json'}")
    session = spec["session"]
    command = [
        spec["python"],
        str(base / "remote_amber_driver.py"),
        "--config",
        str(base / "config.json"),
    ]
    script = cwd / "remote_run.sh"
    script.write_text(
        "#!/usr/bin/env bash\nset -eu\nexec " + shlex.join(command) + "\n"
    )
    copy(spec, str(script), f"{spec['host']}:{base / 'run.sh'}")
    ssh(
        spec,
        [
            "tmux",
            "new-session",
            "-d",
            "-s",
            session,
            "bash " + shlex.quote(str(base / "run.sh")),
        ],
    )
    deadline = time.monotonic() + spec["timeout_seconds"] + 180
    state = None
    while time.monotonic() < deadline:
        result = ssh(spec, ["cat", str(base / "status.json")], check=False)
        if result.returncode == 0:
            candidate = json.loads(result.stdout)
            if candidate["returncode"] is not None:
                state = candidate
                break
        time.sleep(5)
    if state is None:
        raise TimeoutError(f"Remote native status unresolved: {base}")
    copy(spec, f"{spec['host']}:{base / 'minimization'}/", f"{cwd}/")
    for name, expected in state["output_sha256"].items():
        if digest(cwd / name) != expected:
            raise ValueError(f"Returned native output changed: {name}")
    if state["returncode"] == 0 and any(
        not (cwd / name).is_file() for name in ("min.out", "min.rst7")
    ):
        raise ValueError("Successful remote engine omitted required output")
    (cwd / "remote_execution.json").write_text(json.dumps(state, indent=2) + "\n")
    record = {
        "argv": short,
        "cwd": str(base / "minimization"),
        "host": "azalea",
        "returncode": state["returncode"],
        "engine_sha256": spec["engine_sha256"],
    }
    events.append(record)
    with command_log.open("a") as handle:
        handle.write(json.dumps(record) + "\n")
    log.write_text(json.dumps(record, indent=2) + "\n")
    return subprocess.CompletedProcess(short, state["returncode"])


def minimize_prepared(output: Path, config: dict[str, Any]) -> dict[str, Any]:
    """Reuse qualified minimization/postprocessing with explicit SSH transport.

    Args:
        output: Existing source-audited preparation directory.
        config: Original protocol plus a pinned prepared adapter and remote spec.

    Returns:
        Original scientific acceptance plus actual remote execution identity.
    """
    if config["gpu"] != config["remote_amber"]["gpu_uuid"]:
        raise ValueError("Scheduled GPU differs from actual remote GPU")
    source = Path(config["prepared_adapter"])
    if digest(source) != config["prepared_adapter_sha256"]:
        raise ValueError("Qualified prepared minimizer changed")
    module_spec = importlib.util.spec_from_file_location(
        "remote_prepared_adapter", source
    )
    module = importlib.util.module_from_spec(module_spec)
    module_spec.loader.exec_module(module)
    original = module.qualified._run

    def execute(
        argv: list[str],
        cwd: Path,
        env: dict[str, str],
        log: Path,
        command_log: Path,
        inputs: list[Path],
        events: list[dict[str, Any]],
    ) -> subprocess.CompletedProcess[bytes]:
        del env, inputs
        return run_remote(config["remote_amber"], argv, cwd, log, command_log, events)

    module.qualified._run = execute
    try:
        record = module.minimize_prepared(output, config)
    finally:
        module.qualified._run = original
    record["remote_execution"] = json.loads(
        (output / "minimization/remote_execution.json").read_text()
    )
    return record
