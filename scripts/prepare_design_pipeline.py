#!/usr/bin/env python3
"""Bind approved finite upstream stages to qualified automatic downstream tools."""

from __future__ import annotations

import argparse
import logging
from pathlib import Path
import sys

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "src"))
from nyl12_covalent.design_pipeline_builder import build_plan  # noqa: E402
from nyl12_covalent.design_pipeline_manifest import read_json  # noqa: E402


def main() -> None:
    """Write one explicit source-pinned plan without launching jobs."""
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--spec", required=True, type=Path)
    parser.add_argument("--output", required=True, type=Path)
    args = parser.parse_args()
    logging.basicConfig(level=logging.INFO)
    plan = build_plan(read_json(args.spec), args.output)
    logging.info("Prepared automatic plan for %d approved cases", len(plan["cases"]))


if __name__ == "__main__":
    main()
