"""Wait for the isolated upstream runtime, pin its sources, run native MSA."""

from __future__ import annotations

import hashlib
import json
import logging
from pathlib import Path
import shutil
import subprocess
import time


def main() -> None:
    """Start public requests only once a genuine upstream runtime is accepted."""
    logging.basicConfig(level=logging.INFO)
    directory = Path(__file__).resolve().parent
    runtime = directory.parent / "software/upstream/runtime_ready.json"
    state = directory / "server_waiter_state.json"
    state.write_text(
        json.dumps(
            {"status": "waiting_upstream_runtime", "runtime_gate": str(runtime)},
            indent=2,
        )
        + "\n"
    )
    logging.info("Waiting for genuine upstream acceptance: %s", runtime)
    while not runtime.exists():
        time.sleep(10)
    accepted = json.loads(runtime.read_text())
    if accepted["status"] != "ready":
        raise ValueError("Upstream runtime gate does not say ready")
    executable = directory.parent / "software/upstream/.venv/bin/python"
    result = subprocess.run(
        [
            str(executable),
            "-c",
            "import pathlib,boltz; print(pathlib.Path(boltz.__file__).parent)",
        ],
        check=True,
        text=True,
        capture_output=True,
    )
    package = Path(result.stdout.strip())
    request_path = directory / "server_request.json"
    request = json.loads(request_path.read_text())
    expected = {}
    snapshot = directory / "source_snapshot/server"
    snapshot.mkdir(parents=True, exist_ok=False)
    for relative in ["main.py", "data/msa/mmseqs2.py", "data/const.py"]:
        source = package / relative
        expected[relative] = hashlib.sha256(source.read_bytes()).hexdigest()
        target = snapshot / relative
        target.parent.mkdir(parents=True, exist_ok=True)
        shutil.copyfile(source, target)
    request["expected_module_sha256"] = expected
    request["upstream_runtime_gate_sha256"] = hashlib.sha256(
        runtime.read_bytes()
    ).hexdigest()
    request_path.write_text(json.dumps(request, indent=2) + "\n")
    state.write_text(
        json.dumps(
            {
                "status": "running_native_public_provider",
                "request": str(request_path),
                "request_sha256": hashlib.sha256(request_path.read_bytes()).hexdigest(),
            },
            indent=2,
        )
        + "\n"
    )
    logging.info("Starting genuine upstream native public provider")
    subprocess.run(
        [
            str(executable),
            str(directory / "prepare_native_msas.py"),
            "--request",
            str(request_path),
        ],
        check=True,
    )
    state.write_text(
        json.dumps(
            {
                "status": "complete",
                "ready": str(directory / "server/attempt01/ready.json"),
            },
            indent=2,
        )
        + "\n"
    )


if __name__ == "__main__":
    main()
