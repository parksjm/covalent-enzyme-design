"""Continue exactly one explicitly pinned accepted BSD prefix on Azalea."""

from __future__ import annotations

import argparse
from pathlib import Path
import socket

from handoff_runtime import run_reviewed_target


def main() -> None:
    """Validate the host and dispatch one immutable handoff history."""
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--prepared", type=Path, required=True)
    parser.add_argument("--label", required=True)
    parser.add_argument("--sha256", required=True)
    args = parser.parse_args()
    if socket.gethostname().split(".")[0] != "azalea":
        raise ValueError("Checkpoint continuation is approved only on Azalea")
    run_reviewed_target(args.prepared, args.label, args.sha256, 28)


if __name__ == "__main__":
    main()
