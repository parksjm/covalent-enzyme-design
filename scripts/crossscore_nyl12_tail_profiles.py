#!/usr/bin/env python3
"""Execute the approved finite common237-context native crossscore."""

from __future__ import annotations

import argparse
from pathlib import Path
import sys

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "src"))
from nyl12_covalent.tail_profile_crossscore import crossscore  # noqa: E402


def main() -> None:
    """Parse immutable cohort and explicit CUDA/runtime source arguments."""
    parser = argparse.ArgumentParser(description=__doc__)
    for name in ("manifest", "generation", "output", "wrapper", "journal_script"):
        parser.add_argument(name, type=Path)
    parser.add_argument("gpu")
    args = parser.parse_args()
    crossscore(
        args.manifest,
        args.generation,
        args.output,
        args.wrapper,
        args.gpu,
        args.journal_script,
    )


if __name__ == "__main__":
    main()
