"""Read-only campaign inventory; process races are reported explicitly."""

import datetime
import json
import logging
import os
from pathlib import Path
import subprocess
from typing import Any

LOGGER = logging.getLogger(__name__)
ROOT = Path("/data/jpc/covalent-enzyme-design")
BASE = Path(
    "qmmm/pa6_flipped_model30/12_nterminal_relay/umbrella_sampling/full_path_300K"
)


def collect_processes(root: Path, proc: Path) -> dict[str, Any]:
    """Collect campaign processes and report transient read failures.

    Args:
        root: Campaign repository root.
        proc: Process filesystem root, normally /proc.

    Returns:
        Processes, aggregate external count and explicit collection errors.
    """
    processes, errors = [], []
    external = 0
    for path in proc.glob("[0-9]*"):
        try:
            uid = path.stat().st_uid
            state = (path / "stat").read_text().split()[2]
            name = (path / "comm").read_text().strip()
            if state == "Z":
                continue
            if uid != os.getuid():
                external += 1
                continue
            if not any(
                token in name.lower()
                for token in (
                    "sander",
                    "pmemd",
                    "g16",
                    "python",
                    "pytest",
                    "vllm",
                    "ollama",
                )
            ):
                continue
            cwd = Path(os.readlink(path / "cwd"))
            if not cwd.is_relative_to(root):
                continue
            processes.append(
                dict(
                    pid=int(path.name),
                    name=name,
                    state=state,
                    cwd=str(cwd),
                    threads=len(list((path / "task").iterdir())),
                )
            )
        except (OSError, ValueError, IndexError) as exc:
            message = f"{path}: {type(exc).__name__}: {exc}"
            LOGGER.warning("Process collection failed: %s", message)
            errors.append(message)
    return dict(
        processes=processes,
        external_aggregate={"non_z_processes": external},
        process_errors=errors,
    )


def collect_statuses(root: Path) -> dict[str, Any]:
    """Read selected native receipts and return explicit malformed/read errors."""
    statuses, errors = [], []
    for branch in (
        "activation_support_boundary_20261128",
        "additional_sampling_20261126",
        "analysis",
    ):
        for path in (root / BASE / branch).rglob("*status.json"):
            if "source" in path.parts or "snapshot" in path.parts:
                continue
            if branch == "analysis" and not any(
                token in str(path)
                for token in (
                    "support_refresh_20261128_evening/pooled80_uncertainty",
                    "attack_tail_extension_20261128",
                    "boundary",
                    "latest106",
                    "main100_continuation",
                )
            ):
                continue
            try:
                statuses.append(
                    dict(
                        path=str(path.relative_to(root)),
                        data=json.loads(path.read_text()),
                    )
                )
            except (OSError, ValueError) as exc:
                message = f"{path}: {type(exc).__name__}: {exc}"
                LOGGER.warning("Status collection failed: %s", message)
                errors.append(message)
    return dict(statuses=statuses, status_errors=errors)


def command_status(command: list[str]) -> dict[str, Any]:
    """Return command output and explicit failure details without hiding errors."""
    try:
        result = subprocess.run(command, capture_output=True, text=True, timeout=15)
    except (OSError, subprocess.TimeoutExpired) as exc:
        LOGGER.warning("Inventory command failed: %s", exc)
        return dict(command=command, error=str(exc), returncode=None)
    return dict(
        command=command,
        returncode=result.returncode,
        stdout=result.stdout.splitlines(),
        stderr=result.stderr.splitlines(),
    )


def main() -> None:
    """Emit a fresh JSON inventory to stdout without changing scientific files."""
    result = dict(
        host=os.uname().nodename,
        time=datetime.datetime.now(datetime.timezone.utc).isoformat(),
        **collect_processes(ROOT, Path("/proc")),
        **collect_statuses(ROOT),
    )
    result["tmux"] = command_status(["tmux", "list-sessions", "-F", "#{session_name}"])
    result["gpu"] = command_status(
        [
            "nvidia-smi",
            "--query-gpu=index,utilization.gpu,memory.used",
            "--format=csv,noheader",
        ]
    )
    import sys

    sys.stdout.write(json.dumps(result) + "\n")


if __name__ == "__main__":
    logging.basicConfig(level=logging.WARNING)
    main()
