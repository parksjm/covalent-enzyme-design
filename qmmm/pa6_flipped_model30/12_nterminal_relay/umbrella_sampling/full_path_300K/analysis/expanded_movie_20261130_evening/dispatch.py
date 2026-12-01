"""Dispatch bounded native snapshot extraction to manifest-declared hosts."""

from __future__ import annotations

from collections import defaultdict
import json
from pathlib import Path
import shlex
import subprocess
import sys

from movie_checks import sha
from prepare import BASE, FREEZE, WORK


def main() -> None:
    """Resolve exact physical sources and extract each selected native sample."""
    selection = json.loads((WORK / "selection.json").read_text())
    old = json.loads(
        (BASE / "analysis/all_history_movie_20261129/plan.json").read_text()
    )
    hosts = {r["path"]: r["host"] for r in old["blocks"]}
    state_hosts = defaultdict(set)
    for block in old["blocks"]:
        state_hosts[block["state_id"]].add(block["host"])
    config = json.loads((WORK.parent / "morning_latest_canonical_20261130/source/config.json").read_text())
    mapping = json.loads(
        (Path(selection["previous_bundle"]) / "qm_indices.json").read_text()
    )
    kept = sorted(
        mapping["original_to_stripped_index_0based"],
        key=lambda x: mapping["original_to_stripped_index_0based"][x],
    )
    groups = defaultdict(list)
    ssh_by_host = {}
    for row in selection["frames"]:
        receipt = Path(row["receipt"])
        remote_metadata = not receipt.exists()
        if remote_metadata:
            receipt = WORK / "native_metadata" / receipt.relative_to("/")
        if sha(receipt) != row["receipt_sha256"]:
            raise ValueError("Accepted native receipt changed")
        acceptance = json.loads(receipt.read_text())
        matches = [
            (k, h)
            for k, h in acceptance["native_artifacts_sha256"].items()
            if k.endswith("/trajectory.nc")
        ]
        if len(matches) != 1:
            raise ValueError("Native trajectory identity is ambiguous")
        row["native_trajectory_sha256"] = matches[0][1]
        if Path(row["source"]).exists():
            host = "violet"
            row["native_source"] = row["source"]
        else:
            label = row["state_id"].split("/")[-1]
            deployments = [d for d in config["deployments"] if label in d["labels"]]
            if remote_metadata:
                host = "azalea"
            elif len(deployments) == 1:
                deployment = deployments[0]
                host = deployment["host"]
                ssh_by_host[host] = deployment["ssh_args"]
            elif str(receipt) in hosts:
                host = hosts[str(receipt)]
            elif len(state_hosts[row["state_id"]]) == 1:
                host = next(iter(state_hosts[row["state_id"]]))
            else:
                raise ValueError(f"No declared host for {receipt}")
            process = json.loads((receipt.parent / "process.json").read_text())
            row["native_source"] = str(Path(process["cwd"]) / "trajectory.nc")
        row["native_host"] = host
        groups[host].append(row)
    (WORK / "selection_with_native_sources.json").write_text(
        json.dumps(selection, indent=2) + "\n"
    )
    for host, rows in groups.items():
        plan = WORK / f"export_{host}.json"
        plan.write_text(
            json.dumps(
                dict(kept_original_ids_1based=list(map(int, kept)), frames=rows),
                indent=2,
            )
            + "\n"
        )
        output = WORK / f"native_{host}.npz"
        if host == "violet":
            subprocess.run(
                [
                    sys.executable,
                    str(WORK / "export_native.py"),
                    str(plan),
                    str(output),
                ],
                check=True,
            )
            continue
        ssh = [
            "ssh",
            *ssh_by_host.get(
                host, ["-i", "/home/jpc/.ssh/id_ed25519_aster", "-o", "BatchMode=yes", "-o", "IdentitiesOnly=yes"]
            ),
        ]
        remote = "/tmp/nyl12_expanded_movie_20261130_evening"
        subprocess.run(ssh + [host, shlex.join(["mkdir", "-p", remote])], check=True)
        subprocess.run(
            [
                "rsync",
                "-a",
                "-e",
                shlex.join(ssh),
                str(plan),
                str(WORK / "export_native.py"),
                f"{host}:{remote}/",
            ],
            check=True,
        )
        python = "/data/jpc/code/ambertools26/venv/bin/python"
        command = [
            "env",
            "OMP_NUM_THREADS=1",
            "OPENBLAS_NUM_THREADS=1",
            "nice",
            "-n",
            "19",
            python,
            remote + "/export_native.py",
            remote + "/" + plan.name,
            remote + "/" + output.name,
        ]
        with (WORK / f"export_{host}.log").open("w") as log:
            subprocess.run(
                ssh + [host, shlex.join(command)],
                check=True,
                stdout=log,
                stderr=subprocess.STDOUT,
            )
        subprocess.run(
            [
                "rsync",
                "-a",
                "-e",
                shlex.join(ssh),
                f"{host}:{remote}/{output.name}",
                f"{host}:{remote}/{output.with_suffix('.json').name}",
                str(WORK) + "/",
            ],
            check=True,
        )


if __name__ == "__main__":
    main()
