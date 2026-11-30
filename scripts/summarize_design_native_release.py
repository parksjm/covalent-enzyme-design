#!/usr/bin/env python3
"""Write a numerical live status view for an explicitly declared native cohort."""

from __future__ import annotations

import argparse
import json
import logging
import os
from pathlib import Path
import sys
import tempfile

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "src"))
from nyl12_covalent.design_native_status import summarize_native_release  # noqa: E402


def main() -> None:
    """Atomically render native receipts and exact owned tmux status into JSON."""
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--release", type=Path, required=True)
    parser.add_argument("--job-status", type=Path, required=True)
    parser.add_argument("--output", type=Path, required=True)
    args = parser.parse_args()
    logging.basicConfig(level=logging.INFO)
    result = summarize_native_release(args.release, args.job_status)
    with tempfile.NamedTemporaryFile(
        mode="w", dir=args.output.parent, prefix=f".{args.output.name}.", delete=False
    ) as handle:
        json.dump(result, handle, indent=2, allow_nan=False)
        handle.write("\n")
        temporary = Path(handle.name)
    os.replace(temporary, args.output)
    logging.info("Native status written: %s", args.output)


if __name__ == "__main__":
    main()
