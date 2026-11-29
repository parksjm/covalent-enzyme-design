"""Publish current paired intervals only after the exact CI process succeeds."""

from __future__ import annotations

import json
import logging
import os
from pathlib import Path
import shutil
import subprocess
import time

WORK = Path(__file__).resolve().parent
REPO = Path("/data/jpc/covalent-enzyme-design")


def main() -> None:
    """Wait for the source-pinned bootstrap, then execute its qualified publisher."""
    deadline = time.monotonic() + 12 * 3600
    while True:
        status = json.loads((WORK / "ci_job/status.json").read_text())
        if status["exit_status"] is not None:
            if status["exit_status"] != 0:
                raise RuntimeError("Exact current bootstrap failed; no stale intervals")
            break
        if time.monotonic() > deadline:
            raise TimeoutError("Exact current bootstrap completion wait expired")
        time.sleep(30)
    uv = shutil.which("uv")
    if uv is None:
        raise FileNotFoundError("uv executable required")
    env = dict(os.environ, PYTHONPATH=str(REPO / "src"))
    subprocess.run(
        [
            uv,
            "run",
            "python",
            str(WORK / "publication/qualified_publish.py"),
            "--require-ci",
        ],
        cwd=REPO,
        env=env,
        check=True,
    )
    logging.info("Current point plus matching conditional CI published")


if __name__ == "__main__":
    logging.basicConfig(level=logging.INFO)
    main()
