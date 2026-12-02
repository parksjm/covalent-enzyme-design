"""Gate the finite four-history release on paired native canary acceptance."""

from __future__ import annotations

import json
import logging
from pathlib import Path
import subprocess
import sys

BASE = Path(__file__).resolve().parent
LOGGER = logging.getLogger(__name__)


def main() -> None:
    """Run paired canaries then the frozen finite release; fail explicitly."""
    logging.basicConfig(level=logging.INFO)
    subprocess.run([sys.executable, "-B", str(BASE / "qualify_runtime.py")], check=True)
    acceptance = json.loads((BASE / "canary_acceptance.json").read_text())
    if (
        not acceptance["passed"]
        or not acceptance["actual_stage_to_cache_parity_passed"]
    ):
        raise ValueError("Paired native qualification failed")
    LOGGER.info("Paired canaries accepted; starting finite four-history release")
    subprocess.run([sys.executable, "-B", str(BASE / "run_native.py")], check=True)


if __name__ == "__main__":
    main()
