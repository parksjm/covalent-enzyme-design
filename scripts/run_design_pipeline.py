#!/usr/bin/env python3
"""PLAN, RUN or WATCH an explicit finite LigandMPNN/Boltz/Amber/scoring plan."""

from __future__ import annotations

import argparse
import json
import logging
from pathlib import Path
import sys

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "src"))

from nyl12_covalent.design_pipeline import run_once, watch  # noqa: E402
from nyl12_covalent.design_pipeline_manifest import (  # noqa: E402
    read_json,
    validate_plan,
)


def main() -> None:
    """Validate or advance only the cases declared by the approved plan."""
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("mode", choices=["PLAN", "RUN", "WATCH"])
    parser.add_argument("--plan", required=True, type=Path)
    parser.add_argument("--output", required=True, type=Path)
    parser.add_argument("--interval-seconds", type=float, default=60)
    args = parser.parse_args()
    logging.basicConfig(level=logging.INFO)
    if args.mode == "PLAN":
        plan = read_json(args.plan)
        validate_plan(plan)
        result = {"status": "validated", "cases": len(plan["cases"])}
    elif args.mode == "RUN":
        result = run_once(args.plan.resolve(), args.output.resolve())
    else:
        result = watch(
            args.plan.resolve(), args.output.resolve(), args.interval_seconds
        )
    sys.stdout.write(json.dumps(result, indent=2) + "\n")


if __name__ == "__main__":
    main()
