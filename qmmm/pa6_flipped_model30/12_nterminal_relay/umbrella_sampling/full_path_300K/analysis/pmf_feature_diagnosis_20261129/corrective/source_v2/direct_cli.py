"""Stable explicit entry point for isolated corrective relay controls."""

from __future__ import annotations

import argparse
import logging
from pathlib import Path

from direct_prepare import prepare_reviewed_targets, validate_direct_targets
from direct_runtime import run_reviewed_target


def main() -> None:
    """Prepare a reviewed plan or execute exactly one caller-pinned history."""
    parser = argparse.ArgumentParser(description=__doc__)
    commands = parser.add_subparsers(dest="command", required=True)
    prepare = commands.add_parser("prepare")
    prepare.add_argument("--plan", type=Path, required=True)
    prepare.add_argument("--output-name", required=True)
    run = commands.add_parser("run")
    run.add_argument("--prepared", type=Path, required=True)
    run.add_argument("--sha256", required=True)
    run.add_argument("--label", required=True)
    run.add_argument("--expected-count", type=int, required=True)
    args = parser.parse_args()
    logging.basicConfig(level=logging.INFO)
    if args.command == "prepare":
        result = prepare_reviewed_targets(
            args.plan, args.output_name, validate_direct_targets
        )
        logging.info("Prepared immutable direct controls: %s", result)
    else:
        run_reviewed_target(args.prepared, args.label, args.sha256, args.expected_count)


if __name__ == "__main__":
    main()
