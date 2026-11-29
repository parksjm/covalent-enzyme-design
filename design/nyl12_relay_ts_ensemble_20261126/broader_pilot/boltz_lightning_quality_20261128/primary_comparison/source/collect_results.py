"""Deterministic final native comparison after both fixed seed queues terminate."""

from __future__ import annotations

import argparse
import csv
import json
from pathlib import Path
import time

from campaign_common import journal, verify, write
from confidence_metrics import SITES
from predict_case import ARMS, CANDIDATES, SEEDS


def collect(config_path: Path, timeout_hours: float = 48) -> dict:
    """Collect all twelve outcomes, retaining N/A sites for independent failures."""
    config = json.loads(config_path.read_text())
    verify(config["input_sha256"])
    journal(
        config,
        "intent",
        "Collect fixed twelve-case native comparison",
        "Wait deterministic worker terminal receipts",
    )
    deadline = time.monotonic() + timeout_hours * 3600
    while time.monotonic() < deadline:
        paths = [Path(config["workers"]) / f"seed_{seed}.json" for seed in SEEDS]
        if all(path.exists() for path in paths):
            workers = [json.loads(path.read_text()) for path in paths]
            if all(value["status"] == "terminal" for value in workers):
                break
        time.sleep(30)
    else:
        raise TimeoutError("Fixed queues did not reach terminal census")
    models, sites = [], []
    for worker in workers:
        if len(worker["cases"]) != len(CANDIDATES) * len(ARMS):
            raise ValueError("Worker terminal census differs from fixed matrix")
        for value in worker["cases"].values():
            identity = {key: value[key] for key in ("candidate", "actual_seed", "arm")}
            case_work = (
                Path(config["output"])
                / identity["candidate"]
                / f"actual_seed_{identity['actual_seed']}"
                / identity["arm"]
            )
            partial_path = case_work / "confidence_native.json"
            partial = (
                json.loads(partial_path.read_text()) if partial_path.exists() else {}
            )
            model = {
                **identity,
                "status": value["status"],
                "physically_accepted": value.get("physically_accepted"),
                "positive_phi_AB_assigned": value.get("positive_phi_AB_assigned"),
                **partial.get("confidence", {}),
                **value.get("confidence", {}),
                "error": value.get("error"),
                "postprocessing_wall_seconds": value.get("postprocessing_wall_seconds"),
                "prediction_wall_seconds": value.get("prediction_wall_seconds"),
            }
            models.append(model)
            for row in value.get(
                "sites",
                [
                    {"canonical_site": site, "Tier": "N/A", "gate_assignment": None}
                    for site in SITES
                ],
            ):
                sites.append({**identity, **row})
    output = Path(config["comparison"])
    output.mkdir(parents=True, exist_ok=False)
    for name, values in (("model_comparison", models), ("site_comparison", sites)):
        write(output / f"{name}.json", values)
        keys = list(dict.fromkeys(key for value in values for key in value))
        with (output / f"{name}.csv").open("w") as handle:
            writer = csv.DictWriter(handle, fieldnames=keys)
            writer.writeheader()
            writer.writerows(
                {
                    key: json.dumps(item, sort_keys=True)
                    if isinstance(item, (dict, list))
                    else item
                    for key, item in value.items()
                }
                for value in values
            )
    result = {
        "models": len(models),
        "sites": len(sites),
        "failures": sum(value["status"] == "failed" for value in models),
        "interpretation": "End-to-end runtime and MSA-provider factors differ together; no single-factor causal or experimental activity claim. No Amber performed.",
    }
    write(output / "summary.json", result)
    journal(
        config, "outcome", "Fixed twelve-case native comparison", json.dumps(result)
    )
    return result


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("config", type=Path)
    args = parser.parse_args()
    collect(args.config)
