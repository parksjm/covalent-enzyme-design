#!/usr/bin/env python3
"""Prepare or execute the PI-authorized matched product hydration diagnostic."""

from __future__ import annotations

import argparse
import logging
from pathlib import Path
import sys

HERE = Path(__file__).resolve().parent
sys.path.insert(
    0, str(HERE / "source" if (HERE / "source").is_dir() else HERE.parent / "src")
)


def main() -> None:
    """Dispatch explicit preparation and single-replica execution commands."""
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("action", choices=("prepare", "run"))
    parser.add_argument("path", type=Path)
    args = parser.parse_args()
    logging.basicConfig(level=logging.INFO)
    if args.action == "prepare":
        from nyl12_covalent.hydration_pair_prepare import prepare

        prepare(HERE.parent, args.path.resolve())
    else:
        from nyl12_covalent.hydration_pair_runtime import run

        run(args.path)


if __name__ == "__main__":
    main()
