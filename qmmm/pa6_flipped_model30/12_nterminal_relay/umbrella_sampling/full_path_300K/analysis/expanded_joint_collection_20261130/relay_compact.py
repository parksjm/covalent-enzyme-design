"""Manifest-listed compact native-cache relay, always originating on Violet."""

from __future__ import annotations

import hashlib
import json
from pathlib import Path
import shlex
import subprocess
import time

BASE = Path(__file__).resolve().parent
ROOT = Path("/data/jpc/covalent-enzyme-design")
SSH = [
    "ssh",
    "-i",
    "/home/jpc/.ssh/id_ed25519_aster",
    "-o",
    "IdentitiesOnly=yes",
    "-o",
    "BatchMode=yes",
    "-o",
    "ConnectTimeout=20",
]


def journal(phase: str, action: str) -> None:
    """Require active journal appends before every bounded transfer batch.

    Args:
        phase: Intent or outcome.
        action: Exact manifest-listed transport/result description.
    """
    subprocess.run(
        [
            "python3",
            str(ROOT / "scripts/record_agent_action.py"),
            "--log",
            str(ROOT / "output_agent_actions/20261021.jsonl"),
            "--agent",
            "expanded_joint_compact_relay",
            "--phase",
            phase,
            "--action",
            action,
            "--permission-mode",
            "escalated",
            "--reason",
            "PIauthorized Verbena→Violet→Azalea compactacceptedcache return",
            "--rollback",
            "Preserve all native data and transport evidence; do not signal scientific jobs",
        ],
        check=True,
    )


def digest(path: Path) -> str:
    """Return one retained compact artifact's SHA256.

    Args:
        path: Exact manifest-listed file.

    Returns:
        Hexadecimal source identity.
    """
    return hashlib.sha256(path.read_bytes()).hexdigest()


def main() -> None:
    """Export native caches and relay exact manifest-listed JSON/NPZ for85h maximum."""
    config = json.loads((BASE / "transport_config.json").read_text())
    started = time.monotonic()
    target = BASE / "verbena_returned"
    target.mkdir(exist_ok=False)
    while time.monotonic() - started < 85 * 3600:
        remote = config["remote"]
        env = " ".join(
            f"{k}={shlex.quote(v)}" for k, v in remote["environment"].items()
        )
        command = [
            remote["python"],
            "-B",
            remote["exporter"],
            "--binding",
            remote["binding"],
            "--output",
            remote["cache"],
        ]
        journal(
            "intent",
            "Remoteexport "
            + json.dumps(SSH + [remote["host"], env + " " + shlex.join(command)]),
        )
        subprocess.run(
            SSH + [remote["host"], env + " " + shlex.join(command)],
            check=True,
            timeout=240,
        )
        subprocess.run(
            [
                "rsync",
                "-a",
                "-e",
                shlex.join(SSH),
                f"{remote['host']}:{remote['cache']}/inventory.json",
                str(target / "inventory_candidate.json"),
            ],
            check=True,
            timeout=120,
        )
        inventory = json.loads((target / "inventory_candidate.json").read_text())
        names = []
        for job in inventory["jobs"]:
            for block in job["blocks"]:
                relative = Path(block["path"]).relative_to(remote["cache"])
                names.extend(
                    [str(relative / "cache.json"), str(relative / "values.npz")]
                )
        manifest = target / "transfer_files.txt"
        manifest.write_text("".join(name + "\n" for name in sorted(set(names))))
        subprocess.run(
            [
                "rsync",
                "-a",
                "--files-from=" + str(manifest),
                "-e",
                shlex.join(SSH),
                f"{remote['host']}:{remote['cache']}/",
                str(target) + "/",
            ],
            check=True,
            timeout=240,
        )
        hashes = {}
        for job in inventory["jobs"]:
            for block in job["blocks"]:
                relative = Path(block["path"]).relative_to(remote["cache"])
                folder = target / relative
                if digest(folder / "cache.json") != block["cache_sha256"]:
                    raise ValueError("Cache receipt transport hash differs")
                proof = json.loads((folder / "cache.json").read_text())
                if digest(folder / "values.npz") != proof["values_sha256"]:
                    raise ValueError("Native compact payload transport hash differs")
                hashes[str(relative / "cache.json")] = digest(folder / "cache.json")
                hashes[str(relative / "values.npz")] = proof["values_sha256"]
        destination = config["azalea_cache"]
        subprocess.run(
            [
                "rsync",
                "-a",
                "--files-from=" + str(manifest),
                str(target) + "/",
                f"azalea:{destination}/",
            ],
            check=True,
            timeout=240,
        )
        (target / "inventory.json").write_text(json.dumps(inventory, indent=2) + "\n")
        subprocess.run(
            [
                "rsync",
                "-a",
                str(target / "inventory.json"),
                f"azalea:{destination}/inventory.json",
            ],
            check=True,
            timeout=120,
        )
        receipt = dict(
            command=command,
            manifest_sha256=digest(manifest),
            files_sha256=hashes,
            origin="violet",
            native_writes=False,
            original_coordinates_transferred=False,
        )
        with (target / "transport.jsonl").open("a") as stream:
            stream.write(json.dumps(receipt) + "\n")
        journal(
            "outcome",
            "Manifest-listed native compact relay verified " + json.dumps(receipt),
        )
        if all(j["process_state"] == "completed" for j in inventory["jobs"]):
            return
        time.sleep(300)
    raise TimeoutError("Compact native relay reached85h cap")


if __name__ == "__main__":
    main()
