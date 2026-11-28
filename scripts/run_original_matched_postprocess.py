"""Run independently queued matched native-confidence and geometry reporting."""

from __future__ import annotations

import argparse
import json
import logging
from pathlib import Path

from nyl12_covalent.matched_postprocess import (
    _journal,
    run_postprocess,
    wait_for_controller,
)


def main() -> None:
    """Execute one frozen, explicitly configured post-controller workflow."""
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--config", required=True, type=Path)
    args = parser.parse_args()
    config = json.loads(args.config.read_text())
    _journal(config, "intent", "Wait for terminal controller process receipt")
    code = wait_for_controller(Path(config["controller_status"]))
    _journal(
        config,
        "outcome",
        f"Controller terminal exit {code}; continue independent native confidence",
    )
    report = run_postprocess(config)
    if report["geometry"]["exit_status"] or any(
        result["status"] != "completed" for result in report["cases"].values()
    ):
        raise SystemExit(1)


if __name__ == "__main__":
    logging.basicConfig(level=logging.INFO)
    main()
