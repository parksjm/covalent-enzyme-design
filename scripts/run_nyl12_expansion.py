#!/usr/bin/env python3
"""Run strict expansion qualification or explicitly released finite sampling."""

from __future__ import annotations

import argparse
import json
from pathlib import Path
import sys

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "src"))
from nyl12_covalent.expansion_campaign import generate  # noqa: E402
from nyl12_covalent.expansion_profiles import validate_expansion_profile  # noqa: E402
from nyl12_covalent.tail_profile_native import qualify  # noqa: E402


def main() -> None:
    """Execute a native gate; generation requires explicit prior PI policy release."""
    parser = argparse.ArgumentParser(description=__doc__)
    sub = parser.add_subparsers(dest="operation", required=True)
    native = sub.add_parser("qualify-native")
    native.add_argument("request", type=Path)
    native.add_argument("output", type=Path)
    generation = sub.add_parser("generate-native")
    generation.add_argument("manifest", type=Path)
    generation.add_argument("release", type=Path)
    generation.add_argument("output", type=Path)
    args = parser.parse_args()
    if args.operation == "qualify-native":
        qualify(
            json.loads(args.request.read_text()),
            args.output,
            profile_validator=validate_expansion_profile,
        )
    else:
        generate(args.manifest, args.release, args.output)


if __name__ == "__main__":
    main()
