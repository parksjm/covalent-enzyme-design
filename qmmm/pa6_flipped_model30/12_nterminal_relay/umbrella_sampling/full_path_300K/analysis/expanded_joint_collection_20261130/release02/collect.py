"""Persistent bounded collection, explicit source failures and full mixed-bias fits."""

from __future__ import annotations

from datetime import datetime, timezone
import json
from pathlib import Path
import shlex
import subprocess
import time

from combination_gate import combination_gate
from export_native import export
from fit_checkpoint import build, fit
from runtime import BASE, failure, journal, verify
from nyl12_covalent.neb_umbrella_campaign import digest, write_json


def collect_one(binding: dict, config: dict) -> dict:
    """Export accepted source blocks on their actual host and return compact caches.

    Args:
        binding: Exact prospectively qualified native source-host binding.
        config: Frozen release configuration.

    Returns:
        Inventory referencing locally validated immutable cache payloads.
    """
    if binding["host"] == "violet_staged":
        descriptor = json.loads(Path(binding["binding"]).read_text())
        path = Path(binding["cache"]) / "inventory.json"
        if not path.exists():
            return dict(
                jobs=[
                    dict(**job, blocks=[], process_state="violet_transport_pending")
                    for job in descriptor["jobs"]
                ],
                failed=[],
                native_engines=None,
            )
        result = json.loads(path.read_text())
        for job in result["jobs"]:
            for block in job["blocks"]:
                relative = Path(block["path"]).relative_to(binding["remote_cache"])
                block["path"] = str(Path(binding["cache"]) / relative)
        return result
    if binding["host"] == "azalea":
        descriptor = json.loads(Path(binding["binding"]).read_text())
        return export(descriptor, descriptor["reference"], Path(binding["cache"]))
    command = [
        binding["python"],
        "-B",
        binding["exporter"],
        "--binding",
        binding["binding"],
        "--output",
        binding["cache"],
    ]
    env = " ".join(
        f"{key}={shlex.quote(value)}" for key, value in binding["environment"].items()
    )
    remote = env + " " + shlex.join(command)
    subprocess.run(
        ["ssh", "-o", "BatchMode=yes", binding["host"], remote], check=True, timeout=240
    )
    target = BASE / "remote_cache" / binding["name"]
    target.mkdir(parents=True, exist_ok=True)
    pull = [
        "rsync",
        "-a",
        "--prune-empty-dirs",
        "--include=*/",
        "--include=*.npz",
        "--include=*.json",
        "--exclude=*",
        f"{binding['host']}:{binding['cache']}/",
        str(target) + "/",
    ]
    subprocess.run(pull, check=True, timeout=240)
    result = json.loads((target / "inventory.json").read_text())
    for job in result["jobs"]:
        for block in job["blocks"]:
            relative = Path(block["path"]).relative_to(binding["cache"])
            block["path"] = str(target / relative)
    return result


def milestones(inventories: list[dict]) -> set[str]:
    """Select bounded first-eligibility, continuation and completed-pool checkpoints.

    Args:
        inventories: Current accepted native prefixes and explicit group labels.

    Returns:
        Computational checkpoint names whose exact gates currently pass.
    """
    jobs = [job for inv in inventories for job in inv["jobs"]]
    old = [len(j["blocks"]) for j in jobs if not j["new_history"]]
    late = [len(j["blocks"]) for j in jobs if j["group"] == "repaired_six"]
    extra = [len(j["blocks"]) for j in jobs if j["group"] == "expanded_twelve"]
    ready = {
        f"continuation_{15 + 5 * i}ps"
        for i in (1, 2, 3)
        if len(old) == 12 and min(old) >= i
    }
    if any(len(j["blocks"]) >= 2 for j in jobs if j["new_history"]):
        ready.add("first_new_eligible_point_only")
    if len(old) == 12 and len(late) == 6 and min(old + late) >= 3:
        ready.add("repaired180_original_subset")
        if len(extra) == 12 and min(extra) >= 3:
            ready.add("final192_all_eligible")
    return ready


def main() -> None:
    """Observe300second checkpoints for48h; never stop or rewrite native workers."""
    config = verify()
    completed: list[str] = []
    started = time.monotonic()
    journal(
        "intent",
        "Start48h bounded collector; exactcommands/configsha256="
        + digest(BASE / "config.json"),
    )
    order = [
        "continuation_20ps",
        "continuation_25ps",
        "continuation_30ps",
        "first_new_eligible_point_only",
        "repaired180_original_subset",
        "final192_all_eligible",
    ]
    while time.monotonic() - started < 48 * 3600:
        verify()
        journal(
            "intent",
            "Native source-bound export batch: " + json.dumps(config["bindings"]),
        )
        inventories = [collect_one(binding, config) for binding in config["bindings"]]
        failed = [f for inv in inventories for f in inv["failed"]]
        journal(
            "outcome",
            "Accepted inventory exported; explicit failures=" + json.dumps(failed),
        )
        gate = combination_gate(config)
        if gate["accepted"]:
            pinned_gate = BASE / "combination_gate.sha256"
            if pinned_gate.exists():
                if pinned_gate.read_text().strip() != gate["descriptor_sha256"]:
                    raise ValueError(
                        "Previously accepted cross-build descriptor changed"
                    )
            else:
                with pinned_gate.open("x") as stream:
                    stream.write(gate["descriptor_sha256"] + "\n")
                journal(
                    "outcome",
                    "Shared-Hamiltonian energy/forces equivalence accepted and pinned:"
                    + json.dumps(gate),
                )
        selected_inventories = (
            inventories
            if gate["accepted"]
            else [
                dict(
                    inv,
                    jobs=[j for j in inv["jobs"] if j["group"] != "expanded_twelve"],
                )
                for inv in inventories
            ]
        )
        ready = milestones(selected_inventories)
        for name in order:
            if name in completed or name not in ready:
                continue
            selected = selected_inventories
            if name == "repaired180_original_subset":
                selected = [
                    dict(
                        inv,
                        jobs=[
                            j for j in inv["jobs"] if j["group"] != "expanded_twelve"
                        ],
                    )
                    for inv in selected_inventories
                ]
            if name.startswith("continuation_"):
                limit = (int(name.split("_")[1][:-2]) - 15) // 5
                selected = [
                    dict(
                        inv,
                        jobs=[
                            dict(j, blocks=j["blocks"][:limit])
                            if not j["new_history"]
                            else j
                            for j in inv["jobs"]
                        ],
                    )
                    for inv in selected
                ]
            data = build(config, selected)
            data["combination_gate"] = gate
            journal(
                "intent", "Full global MBAR and qualified renderer checkpoint " + name
            )
            result = fit(
                data,
                BASE / "checkpoints" / name,
                name,
                config["expected_counts"] if name == "final192_all_eligible" else None,
            )
            completed.append(name)
            journal(
                "outcome", "Point/render accepted computationally " + json.dumps(result)
            )
        write_json(
            BASE / "collector_state.json",
            dict(
                observed_utc=datetime.now(timezone.utc).isoformat(),
                completed=completed,
                failed=failed,
                prefixes={
                    j["label"]: len(j["blocks"])
                    for inv in inventories
                    for j in inv["jobs"]
                },
                process_states={
                    j["label"]: j["process_state"]
                    for inv in inventories
                    for j in inv["jobs"]
                },
                combination_gate=gate,
                pending_inclusion_histories=0 if gate["accepted"] else 12,
                sampling_converged=False,
                scientific_acceptance=False,
            ),
        )
        if "final192_all_eligible" in completed:
            journal(
                "outcome",
                "Full192 final point complete; separate matching200CI queue remains source-gated",
            )
            return
        time.sleep(300)
    raise TimeoutError("Expanded collection reached48h finite budget")


if __name__ == "__main__":
    try:
        main()
    except Exception as error:
        failure(error)
        raise
