"""Publish and optionally watch a bounded allowlist of qualified design reports."""

from __future__ import annotations

import argparse
import logging
import json
import sys
import subprocess
import time
from pathlib import Path

from nyl12_covalent.design_inspection import digest, load, publish

from nyl12_covalent.design_inspection_incremental import backfill_reports, collect_ready

LOGGER = logging.getLogger(__name__)


def main() -> None:
    """Run an immediate publication or bounded five-minute report watcher."""
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--config", required=True, type=Path)
    parser.add_argument("--output", required=True, type=Path)
    parser.add_argument("--watch-hours", type=float, default=0)
    args = parser.parse_args()
    if not 0 <= args.watch_hours <= 72:
        parser.error("watch-hours must be between zero and 72")
    campaign_deadline = load(args.config).get(
        "finish_deadline_unix", time.time() + 72 * 3600
    )
    deadline = time.monotonic() + min(
        args.watch_hours * 3600, max(0, campaign_deadline - time.time())
    )
    previous = None
    args.output = args.output.resolve()
    args.output.mkdir(parents=True, exist_ok=True)

    def journal(phase: str, action: str) -> None:
        subprocess.run(
            [
                sys.executable,
                "scripts/record_agent_action.py",
                "--log",
                "output_agent_actions/20261021.jsonl",
                "--agent",
                "design_inspection_watcher",
                "--phase",
                phase,
                "--action",
                action,
                "--permission-mode",
                "escalated",
                "--reason",
                "Authorized finite canonical inspection publication",
                "--rollback",
                "Preserve immutable snapshots and source campaign artifacts",
            ],
            check=True,
        )

    while True:
        journal(
            "intent",
            "Check exact allowlisted qualified reports/receipts and collect newly completed cases with pinned source callbacks; no scientific campaign changes",
        )
        config = load(args.config)
        extra = backfill_reports(
            config.get("incremental", {}), args.output, sys.executable
        )
        extra += collect_ready(
            config.get("incremental", {}), args.output, sys.executable
        )
        effective = args.output / "effective_source_allowlist.json"
        effective.write_text(
            json.dumps({**config, "sources": config["sources"] + extra}, indent=2)
        )
        paths = [
            Path(s[k])
            for s in load(effective)["sources"]
            for k in ("ranking", "report")
        ]
        signature = [(str(p), digest(p) if p.exists() else None) for p in paths]
        if signature != previous:
            LOGGER.info("Published %s", publish(effective, args.output))
            previous = signature
        journal(
            "outcome",
            "Qualified report/receipt check complete; inspection/current atomically published if report identities changed",
        )
        if time.monotonic() >= deadline:
            break
        time.sleep(min(300, max(0, deadline - time.monotonic())))


if __name__ == "__main__":
    logging.basicConfig(level=logging.INFO)
    main()
