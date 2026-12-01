"""Persistently gate native production on short actual canary and exporter proof."""

from __future__ import annotations
import json
import os
from pathlib import Path
import subprocess
import sys
import time
from runtime import BASE, journal, verify
from nyl12_covalent.jobs import launch_job
from nyl12_covalent.neb_umbrella_campaign import write_json


def launch(session: str, folder: Path, command: list[str], cores: str) -> None:
    """Launch one source-pinned bounded derived/native job through qualified helper."""
    launch_job(
        session,
        folder,
        BASE,
        ["/usr/bin/taskset", "-c", cores, *command],
        env_overrides=dict(
            PYTHONPATH=str(BASE / "source/src"),
            PYTHONDONTWRITEBYTECODE="1",
            OMP_NUM_THREADS="1",
            OPENBLAS_NUM_THREADS="1",
            MKL_NUM_THREADS="1",
            CUDA_VISIBLE_DEVICES="",
        ),
        input_paths=[BASE / "source_pins.json", BASE / "source_pins.sha256"],
    )


def main() -> None:
    """Launch only after actual native/SCC/chemical/parity/export/merge gates pass."""
    cfg = verify()
    native = Path(cfg["native_root"])
    python = sys.executable
    journal(
        "intent",
        "Start bounded source-pinned100step paired canary; production12 remains gated",
    )
    launch(
        "relay_target12_canary02_20261201",
        native / "canary_job",
        [
            "/usr/bin/timeout",
            "--signal=TERM",
            "--kill-after=60s",
            "30m",
            python,
            "-B",
            str(native / "qualify_runtime.py"),
        ],
        "0-1",
    )
    deadline = time.time() + 1900
    while time.time() < deadline:
        status = native / "canary_job/status.json"
        state = json.loads(status.read_text())
        if state["exit_status"] is not None:
            if state["exit_status"] != 0:
                raise RuntimeError(
                    "Native short canary failed; production retained behind gate"
                )
            break
        time.sleep(30)
    else:
        raise TimeoutError("Native paired canary queue timeout")
    verify()
    subprocess.run(
        [python, "-B", str(BASE / "collect.py"), "canary"], check=True, timeout=600
    )
    if not json.loads((BASE / "integration_acceptance.json").read_text())["passed"]:
        raise ValueError("Actual native-exporter-cache-collector integration missing")
    audit = subprocess.run(
        ["ps", "-eo", "user,pid,psr,pcpu,comm,args", "--sort=-pcpu"],
        check=True,
        capture_output=True,
        text=True,
    )
    (BASE / "preproduction_process_audit.txt").write_text(audit.stdout)
    if os.getloadavg()[0] > 8:
        raise RuntimeError("Host load changed above bounded release resource gate")
    journal(
        "intent",
        "Native canary and actual204matrix integration passed; release12 native CPUworkers0-11, collectorCPU12, CIqueue4CPUs12-15 after native drain; no other jobs signalled",
    )
    launch(
        "relay_target12_native02_20261201",
        native / "native_job",
        [
            "/usr/bin/timeout",
            "--signal=TERM",
            "--kill-after=60s",
            "48h",
            python,
            "-B",
            str(native / "run_native.py"),
        ],
        "0-11",
    )
    launch(
        "relay_target204_collect01_20261201",
        BASE / "collector_job",
        [
            "/usr/bin/timeout",
            "--signal=TERM",
            "--kill-after=60s",
            "49h",
            python,
            "-B",
            str(BASE / "collect.py"),
            "collect",
        ],
        "12",
    )
    launch(
        "relay_target204_ci200_20261201",
        BASE / "ci_job",
        [
            "/usr/bin/timeout",
            "--signal=TERM",
            "--kill-after=60s",
            "85h",
            python,
            "-B",
            str(BASE / "collect.py"),
            "ci",
        ],
        "12-15",
    )
    write_json(
        BASE / "release_state.json",
        dict(
            native_launched=True,
            histories=12,
            workers=12,
            production_ps=15,
            discard_once_ps=5,
            point_milestones_ps=[10, 15],
            final_states=204,
            final_frames=160800,
            CI_replicates=200,
            CI_workers=4,
            sampling_converged=False,
            scientific_acceptance=False,
        ),
    )
    journal(
        "outcome",
        "Native12production and exact204point/CI controllers launched in separate tmux sessions; finite48h native budget; scientific convergence false",
    )


if __name__ == "__main__":
    try:
        main()
    except Exception as error:
        write_json(
            BASE / "gate_failure.json",
            dict(
                error_type=type(error).__name__,
                error=str(error),
                production_launched=False,
            ),
        )
        journal(
            "outcome",
            f"GATE FAILED {type(error).__name__}: {error}; preserve all attempts",
        )
        raise
