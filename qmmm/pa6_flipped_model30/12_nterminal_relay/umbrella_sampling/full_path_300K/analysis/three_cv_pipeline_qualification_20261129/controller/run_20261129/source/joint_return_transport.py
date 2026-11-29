"""Validate explicit host assignments and return compact native artifacts safely."""

from __future__ import annotations

import hashlib
import json
from pathlib import Path
import re
import shlex
import subprocess
from typing import Any

from nyl12_covalent.relay_umbrella_analysis_io import digest


def read(path: str | Path) -> dict:
    """Read an explicitly named JSON object."""
    return json.loads(Path(path).read_text())


def verify_pins(pins: dict[str, str]) -> None:
    """Reject an empty manifest or any changed pinned file."""
    if not pins:
        raise ValueError("Nonempty immutable file manifest required")
    for name, expected in pins.items():
        if not Path(name).is_absolute() or digest(Path(name)) != expected:
            raise ValueError(f"Pinned file changed: {name}")


def scientific_identity(cfg: dict) -> dict:
    """Extract physics and exact native payload identities independently of paths."""
    keys = (
        "physical_hamiltonian_sha256",
        "temperature_K",
        "bias_convention",
        "system",
        "atom_ids_1based",
        "tracked_protons_1based",
        "proton_policy",
        "path_3cv_A",
        "production_horizon_ps",
        "production_discard_once_ps",
    )
    identity = {key: cfg[key] for key in keys}
    identity["frozen_files_sha256"] = cfg["frozen_files_sha256"]
    identity["topology_sha256"] = cfg["external_files_sha256"][cfg["topology"]]
    identity["windows"] = []
    row_keys = ("label", "seed", "bias", "biased_cv_names", "stages", "validation")
    for row in cfg["windows"]:
        identity["windows"].append({key: row[key] for key in row_keys})
        if len(row["validation"]["expected_tracked_hydrogen_owners"]) != 3:
            raise ValueError("Explicit tracked proton reference inventory required")
    return identity


def validate_deployment(config: dict) -> dict:
    """Require disjoint complete assignments and qualified remote configuration pins.

    Args:
        config: Controller JSON with pinned registry, baseline, sources and explicit
            deployments. Each deployment supplies a pinned local remote-config
            snapshot, SSH argv, labels, and pinned qualification gate predicates.

    Returns:
        The validated immutable canonical cohort registry.
    """
    verify_pins(config["pinned_sha256"])
    registry = read(config["registry"])
    cohorts = {c["prepared"]: c for c in registry["cohorts"]}
    assigned: dict[str, set[str]] = {name: set() for name in cohorts}
    for deployment in config["deployments"]:
        name = deployment["local_prepared"]
        if name not in cohorts:
            raise ValueError("Deployment cohort absent from canonical registry")
        cohort = cohorts[name]
        local = read(name)
        if digest(Path(name)) != cohort["sha256"]:
            raise ValueError("Canonical prepared hash differs from registry")
        verify_pins(
            {
                str(Path(name).parent / path): sha
                for path, sha in local["frozen_files_sha256"].items()
            }
        )
        snapshot = Path(deployment["remote_snapshot"])
        if digest(snapshot) != deployment["remote_sha256"]:
            raise ValueError("Remote prepared snapshot hash mismatch")
        if scientific_identity(local) != scientific_identity(read(snapshot)):
            raise ValueError("Remote/native scientific input identity differs")
        labels = deployment["labels"]
        if (
            not labels
            or len(set(labels)) != len(labels)
            or any(not re.fullmatch(r"[A-Za-z0-9][A-Za-z0-9_-]*", x) for x in labels)
            or not set(labels) <= set(cohort["labels"])
            or assigned[name] & set(labels)
        ):
            raise ValueError("Assignments must be safe disjoint declared labels")
        assigned[name].update(labels)
        if not deployment["ssh_args"] or not deployment["gates"]:
            raise ValueError(
                "Explicit SSH arguments and runtime qualification gates required"
            )
        if (
            not re.fullmatch(r"[A-Za-z0-9_.@-]+", deployment["host"])
            or not any("UserKnownHostsFile=" in arg for arg in deployment["ssh_args"])
            or not any(
                "StrictHostKeyChecking=yes" in arg for arg in deployment["ssh_args"]
            )
        ):
            raise ValueError(
                "Explicit strict per-host known-hosts SSH options required"
            )
        for gate in deployment["gates"]:
            verify_pins({gate["path"]: gate["sha256"]})
            record = read(gate["path"])
            if not gate["required_fields"]:
                raise ValueError("Qualification gate predicates required")
            for dotted, expected in gate["required_fields"].items():
                value: Any = record
                for part in dotted.split("."):
                    value = value[part]
                if value != expected:
                    raise ValueError(f"Runtime qualification failed: {dotted}")
    for name, cohort in cohorts.items():
        if assigned[name] != set(cohort["labels"]):
            raise ValueError("Assignment union does not cover canonical cohort")
    return registry


def fetch_remote_config(deployment: dict) -> None:
    """Check current remote configuration bytes against the qualified snapshot."""
    result = subprocess.run(
        [
            "ssh",
            *deployment["ssh_args"],
            deployment["host"],
            shlex.join(["cat", "--", deployment["remote_prepared"]]),
        ],
        check=True,
        stdout=subprocess.PIPE,
        timeout=60,
    )
    if hashlib.sha256(result.stdout).hexdigest() != deployment["remote_sha256"]:
        raise ValueError("Live remote prepared hash changed")


def mirror(config: dict) -> None:
    """Return assigned label subtrees only; canonical prepared files cannot be copied."""
    validate_deployment(config)
    for deployment in config["deployments"]:
        fetch_remote_config(deployment)
        local_base = Path(deployment["local_prepared"]).parent
        remote_base = Path(deployment["remote_prepared"]).parent
        for label in deployment["labels"]:
            destination = local_base / label
            if not destination.is_dir():
                raise ValueError(
                    "Canonical target directory must exist before collection"
                )
            command = [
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
                shlex.join(["ssh", *deployment["ssh_args"]]),
                f"{deployment['host']}:{remote_base}/{label}/",
                f"{destination}/",
            ]
            subprocess.run(command, check=True, timeout=240)
    # Remote-to-local copying never includes cohort roots; verify canonical pins again.
    validate_deployment(config)
