#!/usr/bin/env python3
"""Refresh native metric joins from accepted per-case scoring checkpoints for4h."""

from __future__ import annotations

import csv
import hashlib
import json
import logging
import os
from pathlib import Path
import subprocess
import sys
import time
from typing import Any

ROOT = Path("/data/jpc/covalent-enzyme-design")
OUT = ROOT / "analysis/nyl12_design_metrics_20261130"
SCORES = ROOT / "analysis/nyl12_local_ligand_scores_20261130"


def table(path: Path, rows: list[dict[str, Any]]) -> None:
    """Write the complete accumulated score table."""
    fields = list(dict.fromkeys(k for r in rows for k in r))
    with path.open("w") as handle:
        writer = csv.DictWriter(handle, fieldnames=fields)
        writer.writeheader()
        writer.writerows(rows)


def main() -> None:
    """Watch only score checkpoints; never launch prediction or generation."""
    logging.basicConfig(level=logging.INFO)
    job = Path(sys.argv[1])
    compiler = job / "compile_nyl12_design_metrics.py"
    deadline = time.monotonic() + 4 * 3600
    last = None
    iteration = 0
    while time.monotonic() < deadline:
        sources = list((SCORES / "best10_results01").glob("*_seed_*.json"))
        progress = SCORES / "cohort90_results01/progress.jsonl"
        verified = {}
        if progress.exists():
            for line in progress.read_text().splitlines():
                item = json.loads(line)
                if (
                    item["scoring_status"]
                    != "completed_native_hashes_and_parity_accepted"
                ):
                    raise ValueError(
                        "Full cohort contains an unaccepted score checkpoint"
                    )
                path = progress.parent / (item["case"] + ".json")
                if (
                    hashlib.sha256(path.read_bytes()).hexdigest()
                    != item["case_json_sha256"]
                ):
                    raise ValueError("Completed checkpoint hash mismatch")
                verified[item["case"]] = path
        sources += list(verified.values())
        cases = {}
        hashes = {}
        for path in sources:
            value = json.loads(path.read_text())
            if not {"case", "ligand_scores", "alpha_pairs"} <= value.keys():
                continue
            cases[value["case"]] = value
            hashes[str(path)] = hashlib.sha256(path.read_bytes()).hexdigest()
        fingerprint = json.dumps(hashes, sort_keys=True)
        if fingerprint != last:
            iteration += 1
            staging = job / f"refresh_{iteration:03d}"
            staging.mkdir()
            score_input = staging / "scores"
            score_input.mkdir()
            table(
                score_input / "ligand_scores.csv",
                [r for v in cases.values() for r in v["ligand_scores"]],
            )
            table(
                score_input / "alpha_pairs.csv",
                [r for v in cases.values() for r in v["alpha_pairs"]],
            )
            (score_input / "source_sha256.json").write_text(
                json.dumps(hashes, indent=2) + "\n"
            )
            target = staging / "metrics"
            subprocess.run(
                [
                    sys.executable,
                    str(compiler),
                    "--native-score-directory",
                    str(score_input),
                    "--output",
                    str(target),
                ],
                cwd=ROOT,
                check=True,
            )
            authoritative = target / "metrics_authoritative.json"
            payload = json.loads(authoritative.read_text())
            payload["source_sha256"].update(hashes)
            authoritative.write_text(json.dumps(payload, indent=2) + "\n")
            for path in target.iterdir():
                temporary = OUT / ("." + path.name + ".refresh")
                temporary.write_bytes(path.read_bytes())
                os.replace(temporary, OUT / path.name)
            status = {
                "observed_epoch": time.time(),
                "native_scored_cases": len(cases),
                "iterations": iteration,
                "process_state": "watching",
                "no_scientific_engines_launched": True,
            }
            (job / "refresh_status.json").write_text(
                json.dumps(status, indent=2) + "\n"
            )
            logging.info("Refreshed master from %s native score cases", len(cases))
            last = fingerprint
        if (SCORES / "cohort90_results01/acceptance.json").exists():
            status["process_state"] = "scoring_batch_terminal"
            (job / "refresh_status.json").write_text(
                json.dumps(status, indent=2) + "\n"
            )
            return
        time.sleep(45)
    status["process_state"] = "four_hour_deadline_pending_scores"
    (job / "refresh_status.json").write_text(json.dumps(status, indent=2) + "\n")


if __name__ == "__main__":
    main()
