"""Explicit physical source overlays over unchanged canonical logical histories."""

from pathlib import Path
import shlex
import subprocess

from collection import inventories, plans
from joint_return_transport import fetch_remote_config, validate_deployment


def bindings(config: dict, reference: dict) -> list[tuple[str, tuple]]:
    """Validate assignments and bind each logical worker to one physical directory.

    Args:
        config: Pinned canonical registry and complete qualified deployments.
        reference: Frozen physical Hamiltonian and temperature contract.

    Returns:
        Canonical state IDs paired with original configuration/row/source tuples.
    """
    registry = validate_deployment(config)
    sources = {}
    for dep in config["deployments"]:
        base = Path(dep["destination_base"])
        if not base.is_absolute():
            raise ValueError("Absolute explicit destination required")
        for label in dep["labels"]:
            sources[(dep["local_prepared"], label)] = base
    result = []
    for cfg, row, canonical in plans(registry, reference):
        base = sources[(str(canonical / "prepared.json"), row["label"])]
        result.append((f"{canonical.name}/{row['label']}", (cfg, row, base)))
    physical = [(str(w[2]), w[1]["label"]) for _, w in result]
    if len(set(physical)) != len(result):
        raise ValueError("Physical sources alias distinct logical histories")
    return result


def mirror(config: dict) -> None:
    """Fetch compact assigned label trees into explicitly declared destinations.

    Args:
        config: Qualified deployment records with explicit destination_base.
    """
    validate_deployment(config)
    for dep in config["deployments"]:
        fetch_remote_config(dep)
        base = Path(dep["destination_base"])
        if not base.is_absolute():
            raise ValueError("Absolute explicit destination required")
        for label in dep["labels"]:
            target = base / label
            if not target.is_dir():
                raise ValueError("Provision explicit destination before collection")
            subprocess.run(
                [
                    "rsync",
                    "-a",
                    "--delay-updates",
                    "--timeout=120",
                    "--exclude=prepared.json",
                    "--exclude=prepared.sha256",
                    "--include=*/",
                    "--include=*.json",
                    "--include=*.csv",
                    "--include=*.dat",
                    "--exclude=*",
                    "-e",
                    shlex.join(["ssh", *dep["ssh_args"]]),
                    f"{dep['host']}:{Path(dep['remote_prepared']).parent}/{label}/",
                    f"{target}/",
                ],
                check=True,
                timeout=240,
            )
    validate_deployment(config)


def progress(bound: list[tuple[str, tuple]], reference: dict) -> tuple[list, dict]:
    """Validate selected physical workers and preserve logical IDs in progress.

    Args:
        bound: Complete canonical-ID/source binding list.
        reference: Frozen physical/diagnostic contract.

    Returns:
        Terminal failures and contiguous accepted production horizons by logical ID.
    """
    failures, horizons = [], {}
    for logical, worker in bound:
        _, failed, values = inventories([worker], reference)
        if len(values) != 1:
            raise ValueError("Expected exactly one physical worker")
        failures.extend(
            dict(logical_state_id=logical, physical_failure=x) for x in failed
        )
        horizons[logical] = next(iter(values.values()))
    return failures, horizons
