#!/usr/bin/env python3
"""Write exact genotype/profile acceptance receipts for upstream native prediction."""

from __future__ import annotations

import argparse
from pathlib import Path
import sys

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "src"))
from nyl12_covalent.tail_profile_receipts import write_receipts  # noqa: E402


def main() -> None:
    """Write a new bundle from accepted immutable native generation artifacts."""
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("manifest", type=Path)
    parser.add_argument("generation", type=Path)
    parser.add_argument("output", type=Path)
    args = parser.parse_args()
    write_receipts(args.manifest, args.generation, args.output)


if __name__ == "__main__":
    main()
