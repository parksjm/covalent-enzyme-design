#!/usr/bin/env python3
"""Prepare, qualify or execute an explicitly released prospective tail pilot."""

from __future__ import annotations

import argparse
import json
import logging
from pathlib import Path
import sys

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "src"))

from nyl12_covalent.tail_profile_campaign import generate, prepare  # noqa: E402
from nyl12_covalent.tail_profile_native import qualify  # noqa: E402


def main() -> None:
    """Dispatch one explicit bounded operation without automatic release."""
    parser = argparse.ArgumentParser(description=__doc__)
    sub = parser.add_subparsers(dest="operation", required=True)
    preparation = sub.add_parser("prepare")
    preparation.add_argument("baseline", type=Path)
    preparation.add_argument("output", type=Path)
    qualification = sub.add_parser("qualify-native")
    qualification.add_argument("request", type=Path)
    qualification.add_argument("output", type=Path)
    generation = sub.add_parser("generate-native")
    generation.add_argument("manifest", type=Path)
    generation.add_argument("release", type=Path)
    generation.add_argument("output", type=Path)
    args = parser.parse_args()
    logging.basicConfig(level=logging.INFO)
    if args.operation == "prepare":
        prepare(args.baseline, args.output)
    elif args.operation == "qualify-native":
        qualify(json.loads(args.request.read_text()), args.output)
    else:
        generate(args.manifest, args.release, args.output)


if __name__ == "__main__":
    main()
