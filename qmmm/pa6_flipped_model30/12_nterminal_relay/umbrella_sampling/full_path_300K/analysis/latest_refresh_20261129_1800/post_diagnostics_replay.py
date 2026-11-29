"""Publish exact146 point after its finite native process succeeds."""
import json
import logging
import subprocess
import sys
import time
from pathlib import Path


def main() -> None:
    """Wait at most one hour for the source-pinned point and publish verified grids."""
    work = Path(__file__).resolve().parent
    deadline = time.monotonic() + 3600
    while True:
        status = json.loads((work / "job/status.json").read_text())
        if status["exit_status"] is not None:
            if status["exit_status"] != 0:
                raise RuntimeError("Exact point failed; no prior fit substituted")
            break
        if time.monotonic() > deadline:
            raise TimeoutError("Exact point wait expired")
        time.sleep(20)
    for job in ("publication_job",):
        while json.loads((work / job / "status.json").read_text())["exit_status"] is None:
            if time.monotonic() > deadline:
                raise TimeoutError("Earlier publication/diagnostic wait expired")
            time.sleep(20)
    commands = ["bgp_ordered_overlap_corrected/publish.py", "reactive_support/prepare_frames.py", "reactive_support/analyze.py", "reactive_support/support.py", "reactive_support/plot.py"]
    for command in commands:
        subprocess.run([sys.executable, str(work / command)], check=True)
    logging.info("Verified full146 hard/BGP publication complete")


if __name__ == "__main__":
    logging.basicConfig(level=logging.INFO)
    main()
