"""Launch only the qualified persistent compact-return analysis controller."""

from __future__ import annotations

import hashlib
import json
from pathlib import Path
import subprocess

ROOT = Path("/data/jpc/covalent-enzyme-design")
CONTROLLER = Path(__file__).resolve().parent
RUN = CONTROLLER / "run_20261129"


def main() -> None:
    """Verify the frozen collector preflight and start its explicit analysis command."""
    spec = json.loads((RUN / "launch_spec.json").read_text())
    accepted = json.loads((RUN / "preflight_acceptance.json").read_text())
    current = hashlib.sha256((RUN / "config.json").read_bytes()).hexdigest()
    if accepted["passed"] is not True or current != accepted["config_sha256"]:
        raise ValueError("Pinned controller preflight is missing or changed")
    argv = [
        spec["python"],
        spec["launcher"],
        "launch",
        "--session",
        spec["session"],
        "--output-dir",
        spec["job"],
        "--cwd",
        spec["cwd"],
    ]
    for name in (
        "config.json",
        "source_manifest.json",
        "registry.json",
        "preflight_acceptance.json",
        "launch_spec.json",
        "baseline/sources.json",
        "baseline/weights.npz",
    ):
        argv.extend(["--input", str(RUN / name)])
    argv.extend(["--input", str(Path(__file__).resolve())])
    for key, value in spec["environment"].items():
        argv.extend(["--env", f"{key}={value}"])
    argv.extend(
        ["--", "nice", "-n", "5", spec["python"], spec["monitor"], spec["config"]]
    )
    (RUN / "launch_argv.json").write_text(json.dumps(argv, indent=2) + "\n")
    subprocess.run(argv, check=True)


if __name__ == "__main__":
    main()
