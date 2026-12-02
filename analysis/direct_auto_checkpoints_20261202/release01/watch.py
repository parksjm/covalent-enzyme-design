"""Bounded Violet native export and two-CPU Azalea automatic DIRECT fits."""

from __future__ import annotations

from datetime import datetime, timezone
import json
import logging
from pathlib import Path
import shlex
import subprocess
import sys
import time

from contracts import (
    BASE,
    DEADLINE,
    HORIZONS,
    ROOT,
    digest,
    plan_contract,
    ready,
    verify_release,
    write,
)
from bundle import export

SSH = [
    "ssh",
    "-o",
    "BatchMode=yes",
    "-o",
    "IdentitiesOnly=yes",
    "-i",
    "/home/jpc/.ssh/id_ed25519_aster",
    "-o",
    "ConnectTimeout=15",
    "azalea",
]
REMOTE_PYTHON = "/data/jpc/projects/covalent-enzyme-design/.venv/bin/python"
OUTPUT = BASE.parent / "run01"


def run(command: list[str], *, capture: bool = False) -> str:
    """Execute one explicit command and fail on any error."""
    result = subprocess.run(command, check=True, text=True, capture_output=capture)
    return result.stdout if capture else ""


def remote(arguments: list[str]) -> str:
    """Execute an explicitly shell-quoted argument vector on Azalea."""
    return run([*SSH, shlex.join(arguments)], capture=True)


def journal(phase: str, action: str) -> None:
    """Record each independently gated export or remote analysis launch."""
    run(
        [
            sys.executable,
            str(ROOT / "scripts/record_agent_action.py"),
            "--log",
            str(ROOT / "output_agent_actions/20261021.jsonl"),
            "--agent",
            "direct_auto_checkpoint01",
            "--phase",
            phase,
            "--action",
            action,
            "--permission-mode",
            "escalated",
            "--reason",
            "PI authorized finite60–100 direct analyses; exact native statistics, no MD changes",
            "--rollback",
            "Retain immutable sources/native data; stop only verified analysis watcher if needed",
        ]
    )


def transfer(files: list[str], source: Path, destination: Path, label: str) -> None:
    """Transfer only an explicit manifest list, never trajectory files."""
    manifest = OUTPUT / f"transfer_{label}.txt"
    manifest.write_text("\n".join(files) + "\n")
    remote(["mkdir", "-p", str(destination)])
    run(
        [
            "rsync",
            "-a",
            "--files-from=" + str(manifest),
            "-e",
            "ssh -o BatchMode=yes -o IdentitiesOnly=yes -i /home/jpc/.ssh/id_ed25519_aster",
            str(source) + "/",
            f"azalea:{destination}/",
        ]
    )


def remote_states(job: Path, output: Path) -> dict:
    """Read exact native process and scientific progress receipts."""
    code = (
        "import json;from pathlib import Path;p=Path("
        + repr(str(job / "status.json"))
        + ");q=Path("
        + repr(str(output / "state.json"))
        + ");print(json.dumps(dict(job=json.loads(p.read_text()),analysis=json.loads(q.read_text()) if q.exists() else None)))"
    )
    return json.loads(remote([REMOTE_PYTHON, "-c", code]))


def main() -> None:
    """Stop at all100ps results, native/source failure, or fixed campaign deadline."""
    OUTPUT.mkdir(exist_ok=False)
    verify_release()
    journal(
        "intent",
        "Start separate frozenDIRECT60–100 analysis watcher; native exportViolet nice15oneCPU; Azalea twoCPU24,25 nice15; deadline"
        + DEADLINE,
    )
    deadline = datetime.fromisoformat(DEADLINE).timestamp()
    source_files = [
        *json.loads((BASE / "source_pins.json").read_text()),
        "source_pins.json",
    ]
    transfer(source_files, BASE, BASE, "release")
    completed = []
    for horizon in HORIZONS:
        while time.time() < deadline:
            verify_release()
            plan = plan_contract()
            if ready(horizon, plan):
                break
            write(
                OUTPUT / "state.json",
                dict(
                    phase="waiting_all63_native_accepted",
                    next_horizon_ps=horizon,
                    completed=completed,
                    observed_utc=datetime.now(timezone.utc).isoformat(),
                ),
            )
            time.sleep(min(300, max(0, deadline - time.time())))
        else:
            raise TimeoutError("Fixed campaign analysis deadline reached")
        journal(
            "intent",
            f"Export native{horizon}ps exact63histories with unchangedqualifiedvalidators; actualtrajectory/source hashes; compactonly",
        )
        bundle = OUTPUT / f"bundle_{horizon:03d}ps"
        write(
            OUTPUT / "state.json",
            dict(
                phase="validating_exporting_native",
                horizon_ps=horizon,
                completed=completed,
                observed_utc=datetime.now(timezone.utc).isoformat(),
            ),
        )
        proof = export(horizon, bundle)
        journal(
            "outcome",
            f"Exportaccepted horizon{horizon}; retained{proof['expected_retained_frames']}; manifest"
            + digest(bundle / "manifest.json"),
        )
        transfer(
            [*json.loads((bundle / "manifest.json").read_text()), "manifest.json"],
            bundle,
            bundle,
            f"bundle_{horizon}",
        )
        output = OUTPUT / f"checkpoint_{horizon:03d}ps"
        job = OUTPUT / f"job_{horizon:03d}ps"
        remaining = int(deadline - time.time())
        if remaining <= 0:
            raise TimeoutError("Deadline before remote fit")
        command = [
            REMOTE_PYTHON,
            str(ROOT / "scripts/run_nyl12_job.py"),
            "launch",
            "--session",
            f"direct_auto_{horizon}ps_20261202",
            "--output-dir",
            str(job),
            "--cwd",
            str(BASE),
            "--input",
            str(BASE / "source_pins.json"),
            "--input",
            str(bundle / "manifest.json"),
        ]
        for key, value in {
            "PYTHONPATH": str(BASE / "source/src"),
            "OMP_NUM_THREADS": "1",
            "OPENBLAS_NUM_THREADS": "1",
            "MKL_NUM_THREADS": "1",
            "NUMEXPR_NUM_THREADS": "1",
            "MPLBACKEND": "Agg",
            "CUDA_VISIBLE_DEVICES": "",
            "PYTHONDONTWRITEBYTECODE": "1",
            "LD_LIBRARY_PATH": "/data/jpc/code/ambertools26/venv/lib",
        }.items():
            command.extend(["--env", key + "=" + value])
        command += [
            "--",
            "timeout",
            "--signal=TERM",
            "--kill-after=60s",
            str(remaining) + "s",
            "nice",
            "-n",
            "15",
            "taskset",
            "-c",
            "24,25",
            REMOTE_PYTHON,
            "-B",
            str(BASE / "analyze.py"),
            "--bundle",
            str(bundle),
            "--output",
            str(output),
            "--horizon",
            str(horizon),
        ]
        journal(
            "intent",
            f"LaunchAzalea exactDIRECT{horizon} twoCPU bootstrap, source"
            + digest(BASE / "source_pins.json")
            + " bundle"
            + digest(bundle / "manifest.json"),
        )
        remote(command)
        journal(
            "outcome",
            f"Launched tmuxdirect_auto_{horizon}ps_20261202 nativejob" + str(job),
        )
        while time.time() < deadline:
            state = remote_states(job, output)
            write(
                OUTPUT / "state.json",
                dict(
                    phase="remote_analysis_active",
                    horizon_ps=horizon,
                    remote=state,
                    completed=completed,
                    observed_utc=datetime.now(timezone.utc).isoformat(),
                ),
            )
            if state["job"].get("exit_status") is not None:
                if state["job"]["exit_status"] != 0:
                    raise RuntimeError(f"Remote{horizon}ps analysis failed: {state}")
                break
            time.sleep(min(300, max(0, deadline - time.time())))
        else:
            raise TimeoutError("Fixed campaign deadline during analysis")
        acceptance = json.loads(
            remote(
                [
                    REMOTE_PYTHON,
                    "-c",
                    f"from pathlib import Path;print(Path({str(output / 'acceptance.json')!r}).read_text())",
                ]
            )
        )
        if acceptance["horizon_ps"] != horizon or acceptance["replicates"] != 200:
            raise ValueError("Remote final acceptance differs")
        files = json.loads(
            remote(
                [
                    REMOTE_PYTHON,
                    "-c",
                    f"from pathlib import Path;print(Path({str(output / 'publication_manifest.json')!r}).read_text())",
                ]
            )
        )
        local = OUTPUT / f"returned_{horizon:03d}ps"
        local.mkdir(exist_ok=False)
        names = [*files, "publication_manifest.json", "acceptance.json", "state.json"]
        manifest = OUTPUT / f"return_{horizon}.txt"
        manifest.write_text("\n".join(names) + "\n")
        run(
            [
                "rsync",
                "-a",
                "--files-from=" + str(manifest),
                "-e",
                "ssh -o BatchMode=yes -o IdentitiesOnly=yes -i /home/jpc/.ssh/id_ed25519_aster",
                f"azalea:{output}/",
                str(local) + "/",
            ]
        )
        for name, sha in files.items():
            if digest(local / name) != sha:
                raise ValueError("Returned publication hash differs:" + name)
        completed.append(horizon)
        write(
            OUTPUT / "latest_complete.json",
            dict(
                horizon_ps=horizon,
                publication=str(local),
                point_sha256=acceptance["point_sha256"],
                CI_sha256=acceptance["CI_sha256"],
                manifest_sha256=digest(local / "publication_manifest.json"),
                sampling_converged=False,
            ),
        )
        journal(
            "outcome",
            f"Published hashverifiedDIRECT{horizon}ps point+overlap+halves+CI200; originalrunsuntouched",
        )
    write(
        OUTPUT / "state.json",
        dict(
            phase="completed100ps",
            completed=completed,
            observed_utc=datetime.now(timezone.utc).isoformat(),
        ),
    )


if __name__ == "__main__":
    logging.basicConfig(level=logging.INFO, format="%(asctime)s %(message)s")
    try:
        main()
    except Exception as error:
        if OUTPUT.exists():
            write(
                OUTPUT / "failure.json",
                dict(
                    error=repr(error),
                    observed_utc=datetime.now(timezone.utc).isoformat(),
                ),
            )
        raise
