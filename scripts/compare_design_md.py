#!/usr/bin/env python3
"""Check or compare qualified MD geometry independently of prediction workflows."""

from __future__ import annotations

import argparse
import json
from pathlib import Path
import sys

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "src"))
from nyl12_covalent.design_md_comparison import compare, validate_manifest  # noqa: E402


def main() -> None:
    """Validate a manifest or write one new comparison JSON artifact."""
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("action", choices=("run", "produce", "check", "compare"))
    parser.add_argument("--manifest", type=Path, required=True)
    parser.add_argument("--output", type=Path)
    args = parser.parse_args()
    manifest = json.loads(args.manifest.read_text())
    if args.action == "run":
        if args.output is None:
            parser.error("run requires --output directory")
        from nyl12_covalent.design_md_comparison_run import run_manifest

        run_manifest(manifest, args.output)
        return
    if args.action == "produce":
        if args.output is None:
            parser.error("produce requires --output directory")
        from nyl12_covalent.design_md_geometry_producer import produce

        produce(manifest, args.output)
        return
    if args.action == "check":
        validate_manifest(manifest)
        return
    if args.output is None:
        parser.error("compare requires --output")
    result = compare(manifest)
    with args.output.open("x") as stream:
        stream.write(json.dumps(result, indent=2, allow_nan=False) + "\n")


if __name__ == "__main__":
    main()
