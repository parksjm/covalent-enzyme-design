"""Read accepted Azalea results into this repository and render local figures only."""

import argparse
import hashlib
import importlib.util
import json
from pathlib import Path
import shlex
import subprocess
import time

from curate import curate

SSH = [
    "-i",
    "/home/jpc/.ssh/id_ed25519_aster",
    "-o",
    "BatchMode=yes",
    "-o",
    "ConnectTimeout=30",
    "-o",
    "StrictHostKeyChecking=yes",
]
FILES = [
    "point.json",
    "weights.npz",
    "conditional_ci.json",
    "canary_acceptance.json",
    "acceptance.json",
]
PROBE = """
import hashlib,json,sys
from pathlib import Path
p=Path(sys.argv[1])/'results'
d=dict(native_state=json.loads((p/'native_state.json').read_text()))
for n in ('failure.json','canary_acceptance.json','acceptance.json'):
 if (p/n).exists():d[n]=json.loads((p/n).read_text())
if d.get('acceptance.json',{}).get('process_complete') is True:
 d['files']={n:hashlib.sha256((p/n).read_bytes()).hexdigest() for n in
 ('point.json','weights.npz','conditional_ci.json','canary_acceptance.json','acceptance.json')}
print(json.dumps(d))
"""


def write(path: Path, data: dict) -> None:
    """Atomically retain one local status observation."""
    temporary = path.with_suffix(path.suffix + ".next")
    temporary.write_text(json.dumps(data, indent=2, allow_nan=False) + "\n")
    temporary.replace(path)


def run(command: list[str], log: Path) -> str:
    """Retain exact read/copy command outcomes; never signal or remotely mutate."""
    result = subprocess.run(command, text=True, capture_output=True, timeout=120)
    with log.open("a") as stream:
        stream.write(
            json.dumps(
                dict(
                    command=command,
                    returncode=result.returncode,
                    stdout=result.stdout,
                    stderr=result.stderr,
                )
            )
            + "\n"
        )
    result.check_returncode()
    return result.stdout


def main(path: Path) -> None:
    """Read progress, return accepted files to the same repository, render locally."""
    config = json.loads(path.read_text())
    output = Path(config["output"])
    output.mkdir(parents=True, exist_ok=False)
    log = output / "read_transport_actions.jsonl"
    started = time.monotonic()
    while time.monotonic() - started < 8 * 3600:
        record = json.loads(
            run(
                [
                    "ssh",
                    *SSH,
                    "azalea",
                    shlex.join(["python3", "-c", PROBE, config["remote_root"]]),
                ],
                log,
            )
        )
        write(output / "native_state.json", record["native_state"])
        if "canary_acceptance.json" in record:
            write(output / "canary_acceptance.json", record["canary_acceptance.json"])
        if "failure.json" in record:
            raise RuntimeError(f"Azalea analysis failed: {record['failure.json']}")
        if "files" in record:
            mirror = output / "mirror/full15"
            mirror.mkdir(parents=True)
            for name in FILES:
                target = mirror / name
                run(
                    [
                        "scp",
                        *SSH,
                        f"azalea:{config['remote_root']}/results/{name}",
                        str(target),
                    ],
                    log,
                )
                if (
                    hashlib.sha256(target.read_bytes()).hexdigest()
                    != record["files"][name]
                ):
                    raise ValueError(f"Return-copy source hash mismatch: {name}")
            source = Path(config["publisher_source"])
            if (
                hashlib.sha256(source.read_bytes()).hexdigest()
                != config["publisher_sha256"]
            ):
                raise ValueError("Qualified local renderer source changed")
            spec = importlib.util.spec_from_file_location(
                "qualified_local_ci_render", source
            )
            if spec is None or spec.loader is None:
                raise ImportError(source)
            module = importlib.util.module_from_spec(spec)
            spec.loader.exec_module(module)
            latest, publication = Path(config["latest"]), Path(config["publication"])
            module.main(latest, mirror.parent, publication)
            curate(latest, Path(config["plots"]), publication)
            write(
                output / "acceptance.json",
                dict(
                    local_results_complete=True,
                    exact_return_copy_hashes=True,
                    exact_pool_validated=True,
                    curated_local_plots_updated=True,
                    process_signals=False,
                    outbound_notifications=False,
                    sampling_converged=False,
                    scientific_acceptance=False,
                ),
            )
            return
        time.sleep(60)
    raise TimeoutError("Read-only result return exceeded explicit8h budget")


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("config", type=Path)
    args = parser.parse_args()
    try:
        main(args.config)
    except Exception as error:
        config = json.loads(args.config.read_text())
        output = Path(config["output"])
        output.mkdir(parents=True, exist_ok=True)
        write(
            output / "failure.json",
            dict(error_type=type(error).__name__, error=str(error)),
        )
        raise
