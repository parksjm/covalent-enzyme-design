"""Source-bound finite queue for one exact final192 confidence-interval job."""

from __future__ import annotations

from datetime import datetime, timezone
from pathlib import Path
import json
import shutil
import subprocess
import sys
import time

from runtime import BASE, journal, verify
from nyl12_covalent.neb_umbrella_campaign import digest, write_json


def source_drained(binding: dict) -> bool:
    """Check actual Sander processes under the explicitly declared source roots.

    Args:
        binding: Qualified host, roots and source command environment.

    Returns:
        Whether no native Sander worker remains in any selected source root.
    """
    if binding["host"] == "violet_staged":
        inventory = json.loads((Path(binding["cache"]) / "inventory.json").read_text())
        return inventory["native_engines"] == [] and all(
            j["process_state"] == "completed" for j in inventory["jobs"]
        )
    code = """import json,os,pathlib,sys
roots=json.loads(sys.argv[1]); found=[]
for p in pathlib.Path('/proc').iterdir():
 if not p.name.isdigit(): continue
 try:
  cwd=str((p/'cwd').resolve()); cmd=(p/'cmdline').read_bytes().replace(bytes([0]),b' ').decode()
 except (OSError,UnicodeDecodeError): continue
 if any(cwd.startswith(root+'/') for root in roots) and '/bin/sander ' in cmd: found.append(int(p.name))
print(json.dumps(found))"""
    command = [binding["python"], "-c", code, json.dumps(binding["native_roots"])]
    if binding["host"] != "azalea":
        import shlex

        command = ["ssh", "-o", "BatchMode=yes", binding["host"], shlex.join(command)]
    result = subprocess.run(
        command, check=True, capture_output=True, text=True, timeout=120
    )
    return json.loads(result.stdout) == []


def main() -> None:
    """Queue48h and run36h on4CPUs after exact full192 pool and native drain."""
    config = verify()
    start = time.monotonic()
    final = BASE / "checkpoints/final192_all_eligible"
    journal(
        "intent",
        "Queue final192 exact200 originalsolver CI;48hqueue/36hcompute/4CPU/noGPU; original180observer unchanged",
    )
    while time.monotonic() - start < 48 * 3600:
        verify()
        if (BASE / "failure.json").exists():
            raise RuntimeError("New expanded collector failed; see failure.json")
        accepted = (final / "acceptance.json").exists()
        drained = (
            all(source_drained(binding) for binding in config["bindings"])
            if accepted
            else False
        )
        write_json(
            BASE / "ci_state.json",
            dict(
                observed_utc=datetime.now(timezone.utc).isoformat(),
                phase="queued_exact192_pool_and_native_drain",
                final_checkpoint_exists=accepted,
                native_sources_drained=drained,
                completed_refits=None,
                sampling_converged=False,
            ),
        )
        if accepted and drained:
            break
        time.sleep(300)
    else:
        raise TimeoutError("Final192 CI queue exceeded48h")
    journal("intent", "Snapshot exact final192 accepted pool and source identities")
    target = BASE / "ci_data"
    target.mkdir()
    names = ["pool.npz", "point.json", "canonical_sources.json", "acceptance.json"]
    for name in names:
        shutil.copy2(final / name, target / name)
    hashes = {name: digest(target / name) for name in names}
    if any(digest(final / name) != sha for name, sha in hashes.items()):
        raise ValueError("Final192 changed during immutable snapshot")
    write_json(BASE / "ci_data_sources.json", hashes)
    journal("outcome", "Final192 immutable snapshot:" + json.dumps(hashes))
    command = [
        "/usr/bin/timeout",
        "--signal=TERM",
        "--kill-after=60s",
        "36h",
        sys.executable,
        "-B",
        str(BASE / "run_ci.py"),
    ]
    journal("intent", "Launch exact final192200refit command:" + json.dumps(command))
    started = time.monotonic()
    with (BASE / "ci_analysis.log").open("x") as log:
        process = subprocess.Popen(command, stdout=log, stderr=log)
        while process.poll() is None:
            phase = (
                json.loads((BASE / "ci_phase.json").read_text())
                if (BASE / "ci_phase.json").exists()
                else dict(phase="starting")
            )
            write_json(
                BASE / "ci_state.json",
                dict(
                    observed_utc=datetime.now(timezone.utc).isoformat(),
                    **phase,
                    analysis_pid=process.pid,
                    elapsed_seconds=time.monotonic() - started,
                    completed_refits=200
                    if (BASE / "ci_results/conditional_ci.json").exists()
                    else None,
                    sampling_converged=False,
                ),
            )
            time.sleep(60)
    journal(
        "outcome",
        f"Final192 CI exit={process.returncode}; elapsed_seconds={time.monotonic() - started}",
    )
    if process.returncode:
        raise RuntimeError(
            f"Originalsolver final192 CI failed/capped: exit{process.returncode}"
        )
    write_json(
        BASE / "ci_state.json",
        dict(
            phase="completed",
            completed_refits=200,
            scientific_acceptance=False,
            sampling_converged=False,
        ),
    )


if __name__ == "__main__":
    try:
        main()
    except Exception as error:
        write_json(
            BASE / "ci_failure.json",
            dict(error_type=type(error).__name__, error=str(error)),
        )
        journal(
            "outcome",
            f"FAILED final192CI {type(error).__name__}: {error}; preserve evidence",
        )
        raise
