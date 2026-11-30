#!/usr/bin/env python3
"""Pin newly completed native outputs, then invoke qualified preparation."""

from __future__ import annotations

import argparse
from pathlib import Path
import subprocess
import sys

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "src"))
from nyl12_covalent.design_pipeline_builder import resolve_native_config  # noqa: E402


def main() -> None:
    """Resolve the explicit case template once; the pipeline owns provenance."""
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--worker", required=True, type=Path)
    parser.add_argument("--template", required=True, type=Path)
    parser.add_argument("--resolved", required=True, type=Path)
    args = parser.parse_args()
    resolve_native_config(args.template, args.resolved)
    subprocess.run(
        [sys.executable, str(args.worker), "prepare", "--config", str(args.resolved)],
        check=True,
    )


if __name__ == "__main__":
    main()
