"""Reproduce the explicit host transfer into an unused campaign directory."""

import argparse
import json
import logging
from pathlib import Path
import shlex
import subprocess

LOGGER = logging.getLogger(__name__)
ROOT = Path("/data/jpc/covalent-enzyme-design")
BASE = Path(__file__).resolve().parents[1]


def main() -> None:
    """Copy pinned inputs/source, refusing an already deployed configuration."""
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("host", choices=("verbena", "azalea", "bsd-a100"))
    args = parser.parse_args()
    host = args.host
    staged = BASE / "deployment" / host
    assignment = json.loads((staged / "assignment.json").read_text())
    prepared = Path(assignment["remote_prepared"])
    source = Path(assignment["remote_source"])
    remote_root = Path(assignment["remote_root"])
    topology = (
        remote_root
        / "qmmm/pa6_flipped_model30/12_nterminal_relay/umbrella_sampling/full_path_300K/inputs"
    )
    known = (
        ROOT / "provenance/hosts/verbena_known_hosts"
        if host == "verbena"
        else Path("/home/jpc/.ssh/known_hosts")
    )
    ssh = [
        "ssh",
        "-i",
        "/home/jpc/.ssh/id_ed25519_aster",
        "-o",
        "BatchMode=yes",
        "-o",
        "StrictHostKeyChecking=yes",
        "-o",
        f"UserKnownHostsFile={known}",
    ]
    directories = [
        source,
        prepared.parent,
        topology,
        remote_root / BASE.relative_to(ROOT) / "deployment",
    ]
    command = "set -e; " + shlex.join(["mkdir", "-p", *map(str, directories)])
    command += "; " + shlex.join(["test", "!", "-e", str(prepared)])
    subprocess.run([*ssh, host, command], check=True)
    copies = [
        (str(BASE / "deployment/source_snapshot") + "/", str(source) + "/"),
        (str(BASE / "preparation/joint_controls") + "/", str(prepared.parent) + "/"),
        (
            str(ROOT / topology.relative_to(remote_root) / "system.prmtop"),
            str(topology) + "/",
        ),
    ]
    for local, remote in copies:
        subprocess.run(
            [
                "rsync",
                "-a",
                "--exclude=__pycache__/",
                "--exclude=clutter/",
                "--exclude=/prepared.json",
                "--exclude=/prepared.sha256",
                "-e",
                shlex.join(ssh),
                local,
                f"{host}:{remote}",
            ],
            check=True,
        )
    for name in (
        "prepared.json",
        "prepared.sha256",
        "deployment_plan.json",
        "assignment.json",
    ):
        subprocess.run(
            [
                "rsync",
                "-a",
                "-e",
                shlex.join(ssh),
                str(staged / name),
                f"{host}:{prepared.parent}/{name}",
            ],
            check=True,
        )
    for name in ("launch_assigned.py", "source_manifest.json"):
        subprocess.run(
            [
                "rsync",
                "-a",
                "-e",
                shlex.join(ssh),
                str(BASE / "deployment" / name),
                f"{host}:{prepared.parent}/{name}",
            ],
            check=True,
        )
    if host == "bsd-a100":
        guard = BASE / "deployment/sander_disk_guard.sh"
        subprocess.run(
            [
                "rsync",
                "-a",
                "-e",
                shlex.join(ssh),
                str(guard),
                f"{host}:{remote_root / guard.relative_to(ROOT)}",
            ],
            check=True,
        )
    LOGGER.info("Transferred %s; launch separately after acceptance checks", host)


if __name__ == "__main__":
    logging.basicConfig(level=logging.INFO)
    main()
