#!/usr/bin/env python3
"""Run a separately frozen accepted-frame product-base analysis sidecar."""

from __future__ import annotations

import argparse
from pathlib import Path
import sys


def main() -> None:
    """Select the independently frozen sidecar and original pinned imager."""
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("root", type=Path)
    parser.add_argument("--once", action="store_true")
    args = parser.parse_args()
    root = args.root.resolve(strict=True)
    sys.path.insert(0, str(root / "product_base_sidecar/source"))
    from nyl12_covalent.hydration_pair_product_base import scan, watch

    if args.once:
        scan(root)
    else:
        watch(root)


if __name__ == "__main__":
    main()
