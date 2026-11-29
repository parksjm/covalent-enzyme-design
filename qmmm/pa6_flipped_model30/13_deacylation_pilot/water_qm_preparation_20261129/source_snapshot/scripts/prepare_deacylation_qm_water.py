#!/usr/bin/env python3
"""Prepare an existing neutral hydration water for explicit QM qualification."""

from __future__ import annotations

import argparse
import logging
from pathlib import Path

from nyl12_covalent.deacylation_qm_water import prepare


def main() -> None:
    """Prepare only; no native engine, minimization or dynamics is launched."""
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--audit", type=Path, required=True)
    parser.add_argument("--trajectory", type=Path, required=True)
    parser.add_argument("--frame", type=int, required=True)
    parser.add_argument("--water-residue", type=int, required=True)
    parser.add_argument("--output", type=Path, required=True)
    args = parser.parse_args()
    logging.basicConfig(level=logging.INFO)
    report = prepare(
        args.audit, args.trajectory, args.frame, args.water_residue, args.output
    )
    logging.info("Prepared %s: %s", args.output, report["status"])


if __name__ == "__main__":
    main()
