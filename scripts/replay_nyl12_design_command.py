#!/usr/bin/env python3
"""Replay a qualified native LigandMPNN command into a new output directory."""

from __future__ import annotations

import argparse
import hashlib
import json
import logging
import os
from pathlib import Path
import subprocess


def prepare_command(
    template: list[str], output: Path, seed: int, samples: int
) -> list[str]:
    """Preserve qualified flags while selecting a fresh destination and finite draws.

    Args:
        template: Existing qualified native engine argument vector.
        output: New native output directory that must not exist.
        seed: Explicit reproducibility seed.
        samples: Positive finite number of sequence draws.

    Returns:
        Native argument vector with only output, seed and count changed.
    """
    if output.exists() or samples < 1 or seed < 1:
        raise ValueError("Require a fresh destination, positive seed and sample count")
    command = list(template)
    for flag, value in [
        ("--out_folder", str(output)),
        ("--seed", str(seed)),
        ("--number_of_batches", str(samples)),
    ]:
        if command.count(flag) != 1:
            raise ValueError(f"Exactly one qualified {flag} required")
        command[command.index(flag) + 1] = value
    return command


def main() -> None:
    """Export the exact native command; execute only when explicitly requested."""
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--template-command", type=Path, required=True)
    parser.add_argument("--generation-manifest", type=Path, required=True)
    parser.add_argument("--output", type=Path, required=True)
    parser.add_argument("--seed", type=int, required=True)
    parser.add_argument("--samples", type=int, required=True)
    parser.add_argument("--execute", action="store_true")
    args = parser.parse_args()
    command = prepare_command(
        json.loads(args.template_command.read_text()),
        args.output.resolve(),
        args.seed,
        args.samples,
    )
    manifest = json.loads(args.generation_manifest.read_text())
    environment = manifest["baseline"]["environment"]
    paths = [
        args.template_command,
        args.generation_manifest,
        Path(command[1]),
        Path(command[command.index("--checkpoint_ligand_mpnn") + 1]),
        Path(command[command.index("--pdb_path") + 1]),
    ]
    hashes = {
        str(p.resolve()): hashlib.sha256(p.read_bytes()).hexdigest() for p in paths
    }
    for name, expected in manifest["source_sha256"].items():
        if hashlib.sha256(Path(name).read_bytes()).hexdigest() != expected:
            raise ValueError(f"Qualified source changed: {name}")
    payload = {
        "command": command,
        "environment_overrides": environment,
        "source_sha256": hashes,
        "executed": args.execute,
    }
    record = args.output.with_name(args.output.name + ".command.json")
    with record.open("x") as handle:
        handle.write(json.dumps(payload, indent=2) + "\n")
    logging.basicConfig(level=logging.INFO)
    logging.info("Exact native command exported to %s", record)
    if args.execute:
        subprocess.run(command, env={**os.environ, **environment}, check=True)


if __name__ == "__main__":
    main()
