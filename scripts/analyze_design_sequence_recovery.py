#!/usr/bin/env python3
"""Audit an existing Nyl12 generation pool without generating sequences."""

from __future__ import annotations

import argparse
import csv
import hashlib
import json
import logging
from pathlib import Path
import sys

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "src"))
from nyl12_covalent.design_sequence_recovery import (  # noqa: E402
    analyze_recovery,
    mapped_positions,
    precursor_from_copies,
)


def main(argv: list[str] | None = None) -> int:
    """Write immutable JSON and CSV recovery artifacts for a generation directory.

    Args:
        argv: Explicit CLI arguments, or process arguments when omitted.

    Returns:
        Zero after all mapping and output checks succeed.
    """
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--generation", required=True, type=Path)
    parser.add_argument("--output", required=True, type=Path)
    parser.add_argument("--expected-count", required=True, type=int)
    args = parser.parse_args(argv)
    paths = [
        args.generation / "manifest.json",
        args.generation / "deduplicated_pool.json",
    ]
    manifest = json.loads(paths[0].read_text())
    samples = json.loads(paths[1].read_text())
    if len(samples) != args.expected_count:
        raise ValueError("Pool size differs from explicit expected count")
    references = []
    for index in range(1, len(manifest["templates"]) + 1):
        path = args.generation / f"generation_{index:02d}/seqs/ligandmpnn_input.fa"
        paths.append(path)
        lines = path.read_text().splitlines()
        if not lines[0].startswith(">") or lines[1].startswith(">"):
            raise ValueError("Expected native reference FASTA record")
        references.append(precursor_from_copies(lines[1]))
    if len(set(references)) != 1:
        raise ValueError("Template native wild-type references differ")
    result = analyze_recovery(
        references[0], samples, mapped_positions(manifest["mask"])
    )
    result["provenance"] = {
        "inputs_sha256": {
            str(p.resolve()): hashlib.sha256(p.read_bytes()).hexdigest() for p in paths
        },
        "reference_origin": "First native FASTA record, matched across all parents",
        "cohort": str(args.generation.resolve()),
        "identity_definition": "Exact matches / explicit positional denominator; one tied precursor per candidate",
    }
    args.output.mkdir(parents=True, exist_ok=False)
    (args.output / "recovery.json").write_text(
        json.dumps(result, indent=2, allow_nan=False) + "\n"
    )
    for name, rows in [
        ("candidates", result["candidates"]),
        ("per_position", result["per_position"]),
    ]:
        with (args.output / f"{name}.csv").open("x", newline="") as handle:
            writer = csv.DictWriter(handle, fieldnames=list(rows[0]))
            writer.writeheader()
            writer.writerows(
                {
                    k: json.dumps(v, sort_keys=True)
                    if isinstance(v, (dict, list))
                    else v
                    for k, v in row.items()
                }
                for row in rows
            )
    logging.info("Audited %d candidates: %s", len(samples), result["denominators"])
    return 0


if __name__ == "__main__":
    logging.basicConfig(level=logging.INFO)
    raise SystemExit(main())
