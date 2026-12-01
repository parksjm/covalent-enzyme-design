"""Incrementally score the preexisting accepted native cohort with fixed adapter."""

from __future__ import annotations

import argparse
import json
import logging
from pathlib import Path

from alpha_precision import enrich_alpha
from score_native_v2 import digest, score_case, write_csv, write_json

LOGGER = logging.getLogger(__name__)


def main() -> None:
    """Retain an explicit inventory and per-case finite JSON/CSV as work completes."""
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--metrics", type=Path, required=True)
    parser.add_argument("--output", type=Path, required=True)
    args = parser.parse_args()
    args.output.mkdir(exist_ok=False)
    payload = json.loads(args.metrics.read_text())
    cases = payload["native"]["cases"]
    inventory = {
        c["case"]: {
            "case": c["case"],
            "scoring_status": "pending"
            if c["physically_accepted"]
            else "quarantined_native_qc",
        }
        for c in cases
    }
    for failure in payload["failures"]:
        name = failure["case"]
        if name not in inventory:
            inventory[name] = {"case": name, "scoring_status": "native_not_available"}
    write_json(args.output / "inventory_initial.json", list(inventory.values()))
    completed = []
    for case in cases:
        name = case["case"]
        if not case["physically_accepted"]:
            continue
        result = score_case(case, args.output)
        enrich_alpha(result)
        write_json(args.output / f"{name}.json", result)
        for key in ("ligand_scores", "chain_contacts", "alpha_pairs"):
            write_csv(args.output / f"{name}_{key}.csv", result[key])
        completed.append(result)
        inventory[name]["scoring_status"] = (
            "completed_native_hashes_and_parity_accepted"
        )
        inventory[name]["case_json_sha256"] = digest(args.output / f"{name}.json")
        # Append-only progress evidence; final inventory is separately frozen.
        with (args.output / "progress.jsonl").open("a") as handle:
            handle.write(json.dumps(inventory[name]) + "\n")
        LOGGER.info("Accepted %s (%d cases)", name, len(completed))
    for key in ("ligand_scores", "chain_contacts", "alpha_pairs"):
        rows = [row for result in completed for row in result[key]]
        write_json(args.output / f"{key}.json", rows)
        write_csv(args.output / f"{key}.csv", rows)
    write_json(args.output / "inventory_final.json", list(inventory.values()))
    write_csv(args.output / "inventory_final.csv", list(inventory.values()))
    write_json(
        args.output / "acceptance.json",
        {
            "software_acceptance": True,
            "accepted_native_cases": len(completed),
            "quarantined": sum(
                c["scoring_status"] == "quarantined_native_qc"
                for c in inventory.values()
            ),
            "native_not_available": sum(
                c["scoring_status"] == "native_not_available"
                for c in inventory.values()
            ),
            "metrics_path": str(args.metrics),
            "metrics_sha256": digest(args.metrics),
            "legacy_directional_comparisons": sum(
                r["provenance"]["legacy_directional_comparisons"] for r in completed
            ),
            "protocol": "upstream01b8a0e protein_min_d0=1A contact-union5A+8A all8 native-protomer allindividuals; whole native PA6; no postAmber PAE",
        },
    )


if __name__ == "__main__":
    logging.basicConfig(level=logging.INFO)
    main()
