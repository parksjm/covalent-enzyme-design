"""Verify the immutable20-history Azalea release without launching workers."""

import json
import logging
import os
from pathlib import Path
import socket
import sys

BASE = Path(__file__).resolve().parent
sys.path.insert(0, str(BASE / "source_snapshot"))
from nyl12_covalent.relay_targeted import verify_target
from nyl12_covalent.neb_umbrella_campaign import digest


def main() -> None:
    """Assert host, exact reviewed inputs and report fresh host load."""
    if socket.gethostname().split(".")[0] != "azalea":
        raise ValueError("This release requires Azalea")
    expected = "a4782f8b5916a510f1d6fe00b41b94a6ab1de79b4d3ce1a2752e6b0e109eb0b1"
    if digest(BASE / "launch_all20_azalea.sh") != expected:
        raise ValueError("Reviewed launch script changed")
    cohorts = []
    for name, sha in json.loads((BASE / "20_worker_prepared_hashes.json").read_text()):
        cfg = verify_target(Path(name), sha)
        cohorts.append(dict(prepared=name, sha256=sha, histories=len(cfg["windows"])))
    report = dict(passed=True, cohorts=cohorts, cpus=os.cpu_count(),
                  load_average=os.getloadavg(), workers_requested=20,
                  launch_performed=False)
    (BASE / "20_worker_remote_prelaunch_pass.json").write_text(json.dumps(report, indent=2)+"\n")
    logging.info("Remote all-input verification passed: %s", report)


if __name__ == "__main__":
    logging.basicConfig(level=logging.INFO)
    main()
