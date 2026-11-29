"""Gate future publication on completed same-pool point and uncertainty jobs."""

from __future__ import annotations

import argparse
import hashlib
import json
import runpy
from pathlib import Path


def main() -> None:
    """Verify job acceptance and exact frozen inputs before invoking publisher."""
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--require-ci", action="store_true")
    args = parser.parse_args()
    here = Path(__file__).resolve().parent
    work = here.parent

    def read(name: str) -> dict:
        return json.loads((work / name).read_text())

    assert read("job/status.json")["exit_status"] == 0
    accepted = read("acceptance.json")
    assert accepted["process_complete"] and accepted["native_parity_validated"]
    assert accepted["connected"] and accepted["retained_frames"] == 143200
    request = read("analysis_request.json")
    for name in ("dataset", "sources"):
        extension = "npz" if name == "dataset" else "json"
        digest = hashlib.sha256((work / f"{name}.{extension}").read_bytes()).hexdigest()
        assert request[f"{name}_sha256"] == digest
    if args.require_ci:
        assert read("ci_job/status.json")["exit_status"] == 0
        interval = read("uncertainty_acceptance.json")
        assert interval["process_complete"] and interval["replicates"] == 200
        assert interval["block_ps"] == 5
        boot = read("bootstrap_100frames.json")
        for name in ("hard", "BGP"):
            assert len(boot[name]["replicates_pmf"]) == 200
    runpy.run_path(str(here / "plot_full.py"), run_name="__main__")


if __name__ == "__main__":
    main()
