#!/usr/bin/env python3
"""Prepare or execute one explicitly pinned joint relay history."""

import argparse
from pathlib import Path

from nyl12_covalent.relay_joint_prepare import (
    prepare_reviewed_targets,
    validate_joint_targets,
)
from nyl12_covalent.relay_joint_runtime import run_reviewed_target


def main() -> None:
    """Dispatch bounded immutable preparation or one native history."""
    parser = argparse.ArgumentParser(description=__doc__)
    commands = parser.add_subparsers(dest="command", required=True)
    prepare = commands.add_parser("prepare")
    prepare.add_argument("--plan", required=True, type=Path)
    run = commands.add_parser("run")
    run.add_argument("--prepared", required=True, type=Path)
    run.add_argument("--label", required=True)
    run.add_argument("--sha256", required=True)
    run.add_argument("--expected-count", required=True, type=int)
    args = parser.parse_args()
    if args.command == "prepare":
        prepare_reviewed_targets(args.plan, "joint_controls", validate_joint_targets)
    else:
        run_reviewed_target(args.prepared, args.label, args.sha256, args.expected_count)


if __name__ == "__main__":
    main()
