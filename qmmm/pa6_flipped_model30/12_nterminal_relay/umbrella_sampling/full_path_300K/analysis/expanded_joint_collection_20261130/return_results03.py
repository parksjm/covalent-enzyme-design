"""Manifest-listed derived analysis return from Azalea to Violet for85h maximum."""

from __future__ import annotations

import hashlib
import json
from pathlib import Path
import shlex
import subprocess
import time

from relay_compact import journal

BASE = Path(__file__).resolve().parent
REMOTE = BASE / "release03"
STATES = [
    "continuation_20ps",
    "continuation_25ps",
    "continuation_30ps",
    "first_new_eligible_point_only",
    "repaired180_original_subset",
    "final192_all_eligible",
]
FILES = [
    "collector_state.json",
    "ci_state.json",
    "failure.json",
    "ci_failure.json",
    "ci_phase.json",
    "source_pins.json",
    "source_pins.sha256",
    "collector_job/status.json",
    "collector_job/command.json",
    "ci_job/status.json",
    "ci_job/command.json",
    "ci_results/acceptance.json",
    "ci_results/canary_acceptance.json",
    "ci_results/conditional_ci.json",
    "ci_results/point.json",
    "ci_results/weights.npz",
    "ci_results/pooled_point.png",
]
FILES += [
    f"checkpoints/{state}/{name}"
    for state in STATES
    for name in [
        "acceptance.json",
        "point.json",
        "canonical_sources.json",
        "pool.npz",
        "pooled_point.png",
        "relay_full_path.png",
        "relay_full_path.pdf",
    ]
]


def main() -> None:
    """Return only the explicit output list with observed source hashes and failures."""
    target = BASE / "returned03"
    target.mkdir(exist_ok=False)
    started = time.monotonic()
    while time.monotonic() - started < 85 * 3600:
        code = """from pathlib import Path
import json,hashlib,sys
b=Path(sys.argv[1]);names=json.loads(sys.argv[2]);print(json.dumps({name:hashlib.sha256((b/name).read_bytes()).hexdigest() for name in names if (b/name).is_file()}))"""
        command = [
            "ssh",
            "-o",
            "BatchMode=yes",
            "azalea",
            shlex.join(["python3", "-c", code, str(REMOTE), json.dumps(FILES)]),
        ]
        journal("intent", "Manifest-listed Azalea derivedreturn:" + json.dumps(command))
        result = subprocess.run(
            command, check=True, capture_output=True, text=True, timeout=120
        )
        hashes = json.loads(result.stdout)
        manifest = target / "return_files.txt"
        manifest.write_text("".join(name + "\n" for name in hashes))
        pull = [
            "rsync",
            "-a",
            "--files-from=" + str(manifest),
            "azalea:" + str(REMOTE) + "/",
            str(target) + "/",
        ]
        subprocess.run(pull, check=True, timeout=240)
        actual = {
            name: hashlib.sha256((target / name).read_bytes()).hexdigest()
            for name in hashes
        }
        changed = [name for name in hashes if actual[name] != hashes[name]]
        receipt = dict(
            source_sha256=hashes,
            returned_sha256=actual,
            changed_during_transfer=changed,
            commands=[command, pull],
            native_writes=False,
        )
        with (target / "transport.jsonl").open("a") as stream:
            stream.write(json.dumps(receipt) + "\n")
        journal(
            "outcome",
            "Manifest-listed derivedreturn sourcehashes="
            + json.dumps(hashes)
            + "; changesduringtransfer="
            + json.dumps(changed),
        )
        if changed:
            time.sleep(300)
            continue
        if (target / "ci_results/acceptance.json").exists() or (
            target / "ci_failure.json"
        ).exists():
            return
        time.sleep(300)
    raise TimeoutError("Derived analysis return reached85h cap")


if __name__ == "__main__":
    main()
