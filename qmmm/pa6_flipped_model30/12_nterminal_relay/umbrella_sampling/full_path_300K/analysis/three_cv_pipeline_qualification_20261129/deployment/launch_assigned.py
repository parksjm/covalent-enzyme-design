"""Launch only explicitly assigned, fully pinned joint histories on this host."""

import argparse
import json
import logging
from pathlib import Path
import socket
import subprocess
import sys

from nyl12_covalent.relay_targeted import verify_target

LOGGER = logging.getLogger(__name__)


def main() -> None:
    """Verify deployed payloads and start one persistent job per assigned history."""
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("prepared", type=Path)
    args = parser.parse_args()
    prepared = args.prepared.resolve(strict=True)
    assignment = json.loads(prepared.with_name("assignment.json").read_text())
    if socket.gethostname().split(".")[0] != assignment["host"]:
        raise ValueError("Assigned execution host differs from this host")
    cfg = verify_target(prepared, assignment["sha256"])
    labels = assignment["labels"]
    if len(set(labels)) != len(labels) or not set(labels) <= {
        row["label"] for row in cfg["windows"]
    }:
        raise ValueError("Assignment labels are duplicated or undeclared")
    source = Path(assignment["remote_source"])
    environment = {
        **cfg["targets_plan"]["environment"],
        "PYTHONPATH": str(source / "src"),
    }
    launched = []
    for label in labels:
        command = [
            sys.executable,
            str(source / "scripts/run_nyl12_job.py"),
            "launch",
            "--session",
            f"relay_joint_{label}_20261129",
            "--output-dir",
            str(prepared.parent / label / "job"),
            "--cwd",
            assignment["remote_root"],
            "--input",
            str(prepared),
            "--input",
            str(prepared.with_name("source_manifest.json")),
            "--input",
            str(Path(__file__).resolve()),
        ]
        for key, value in environment.items():
            command.extend(["--env", f"{key}={value}"])
        native = [
            "nice",
            "-n",
            "5",
            sys.executable,
            str(source / "scripts/run_relay_joint.py"),
            "run",
            "--prepared",
            str(prepared),
            "--label",
            label,
            "--sha256",
            assignment["sha256"],
            "--expected-count",
            str(len(cfg["windows"])),
        ]
        if "cpu_by_label" in assignment:
            native = ["taskset", "-c", str(assignment["cpu_by_label"][label]), *native]
        subprocess.run([*command, "--", *native], check=True)
        launched.append(label)
        LOGGER.info("Launched %s on %s", label, assignment["host"])
    prepared.with_name("launch_receipt.json").write_text(
        json.dumps(
            {
                "host": assignment["host"],
                "labels": launched,
                "workers": len(launched),
                "existing_jobs_signalled": False,
                "sampling_converged": False,
            },
            indent=2,
        )
        + "\n"
    )


if __name__ == "__main__":
    logging.basicConfig(level=logging.INFO)
    main()
