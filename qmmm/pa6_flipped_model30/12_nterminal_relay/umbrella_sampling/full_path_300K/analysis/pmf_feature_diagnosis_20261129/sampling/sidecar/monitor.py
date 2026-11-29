"""Bounded unattended native geometry return and fixed-prefix pooled checkpoints."""

from __future__ import annotations

import json
import logging
import subprocess
import sys
import time
from datetime import datetime, timezone
from pathlib import Path

from checkpoint import run_checkpoint
from collection import inventories, plans
from nyl12_covalent.relay_pooled_analysis import write
from nyl12_covalent.relay_umbrella_analysis_io import digest

WORK = Path(__file__).resolve().parent
ROOT = Path("/data/jpc/covalent-enzyme-design")


def journal(phase: str, action: str) -> None:
    """Stop dependent mutations if the active append-only journal fails."""
    subprocess.run(
        [
            sys.executable,
            str(WORK / "record_agent_action.py"),
            "--log",
            str(ROOT / "output_agent_actions/20261021.jsonl"),
            "--agent",
            "pmf_sampling_sidecar",
            "--phase",
            phase,
            "--action",
            action,
            "--permission-mode",
            "escalated",
            "--reason",
            "Authorized24worker compact checkpoint collection",
            "--rollback",
            "Retain sources/failed artifacts; no native writes or MD signals",
        ],
        check=True,
    )


def normalize_registry(path: Path) -> dict:
    """Bind a separate immutable20/24worker registry to its exact prepared plans."""
    raw = json.loads(path.read_text())
    groups = {}
    for worker in raw["workers"]:
        name = worker["prepared"]
        item = groups.setdefault(
            name,
            dict(prepared=name, sha256=worker["prepared_sha256"], workers=0, labels=[]),
        )
        if item["sha256"] != worker["prepared_sha256"]:
            raise ValueError("One prepared plan has conflicting registered hashes")
        item["workers"] += 1
        item["labels"].append(worker["label"])
    if (
        raw["total_workers"] not in (20, 24)
        or len(raw["workers"]) != raw["total_workers"]
    ):
        raise ValueError("Unexpected registry size")
    return dict(
        host=raw["host"],
        expected_workers=raw["total_workers"],
        cohorts=list(groups.values()),
        registry_path=str(path),
        registry_sha256=digest(path),
    )


def mirror(registry: dict) -> None:
    """Return compact accepted receipts only; preserve native paths and source hashes."""
    for cohort in registry["cohorts"]:
        base = Path(cohort["prepared"]).parent
        command = [
            "rsync",
            "-a",
            "--delay-updates",
            "--timeout=120",
            "--include",
            "*/",
            "--include",
            "*.json",
            "--include",
            "*.csv",
            "--include",
            "*.dat",
            "--include",
            "prepared.sha256",
            "--exclude",
            "*",
            "-e",
            "ssh -i /home/jpc/.ssh/id_ed25519_aster -o BatchMode=yes -o ConnectTimeout=30",
            f"{registry['host']}:{base}/",
            f"{base}/",
        ]
        subprocess.run(command, check=True, timeout=240)


def main(config_path: Path) -> None:
    """Collect geometry now; freeze24workers before any globalpoint; stop within72h."""
    config = json.loads(config_path.read_text())
    config_hash = digest(config_path)
    frozen = Path(config["frozen"])
    reference = json.loads((frozen / "sources.json").read_text())["config"]
    registry = normalize_registry(Path(config["initial_registry"]))
    started, iteration = time.monotonic(), 0
    signatures, completed = set(), set()
    journal("intent", "Start bounded sidecar configSHA256=" + config_hash)
    try:
        while time.monotonic() - started <= config["deadline_hours"] * 3600:
            iteration += 1
            journal("intent", f"Compact return and native audit iteration{iteration}")
            if digest(config_path) != config_hash:
                raise ValueError("Immutable sidecar config changed")
            for path, expected_hash in config["frozen_sha256"].items():
                if digest(Path(path)) != expected_hash:
                    raise ValueError("Frozen122history checkpoint changed")
            for path, expected_hash in config["pinned_source_sha256"].items():
                if digest(Path(path)) != expected_hash:
                    raise ValueError("Pinned checkpoint source changed")
            if digest(Path(registry["registry_path"])) != registry["registry_sha256"]:
                raise ValueError("Adopted native worker registry changed")
            phase2 = Path(config["final_registry"])
            if registry["expected_workers"] == 20 and phase2.exists():
                candidate = normalize_registry(phase2)
                if candidate["expected_workers"] != 24:
                    raise ValueError("Phase2 registry must contain24workers")
                plans(candidate, reference)
                registry = candidate
                write(WORK / "adopted_24worker_registry.json", registry)
                journal(
                    "outcome",
                    "Adopted immutable24registrySHA256=" + registry["registry_sha256"],
                )
            mirror(registry)
            workers = plans(registry, reference)
            geometry, failed, progress = inventories(workers, reference)
            stamp = datetime.now(timezone.utc).isoformat()
            summary = dict(
                utc=stamp,
                iteration=iteration,
                geometry=geometry,
                worker_production_ps=progress,
                failed=failed,
                expected_workers=registry["expected_workers"],
                registry_sha256=registry["registry_sha256"],
                sampling_converged=False,
            )
            signature = json.dumps(
                [[(g["state_id"], g["stage"]) for g in geometry], failed, progress],
                sort_keys=True,
            )
            if signature not in signatures:
                (WORK / "geometry").mkdir(exist_ok=True)
                write(WORK / "geometry" / f"checkpoint_{iteration:04d}.json", summary)
                signatures.add(signature)
            write(WORK / "geometry_latest.json", summary)
            if failed:
                raise ValueError(
                    "Terminal native/analysis worker failure; seegeometry_latest.json"
                )
            journal(
                "outcome",
                f"Iteration{iteration}: geometryStages={len(geometry)}; "
                f"productionPS={sorted(progress.values())}",
            )
            for horizon in (10, 15):
                if (
                    registry["expected_workers"] == 24
                    and horizon not in completed
                    and all(ps >= horizon for ps in progress.values())
                ):
                    journal(
                        "intent", f"Run fixed{horizon}ps122+24native globalcheckpoint"
                    )
                    run_checkpoint(
                        workers, frozen, WORK / f"production_{horizon}ps", horizon
                    )
                    completed.add(horizon)
                    journal(
                        "outcome",
                        f"Completed{horizon}ps globalcheckpoint; CI={horizon == 15}",
                    )
            write(
                WORK / "monitor_status.json",
                dict(
                    status="running",
                    utc=stamp,
                    completed_checkpoints_ps=sorted(completed),
                    iteration=iteration,
                    expected_workers=registry["expected_workers"],
                    config_sha256=config_hash,
                ),
            )
            if completed == {10, 15}:
                write(
                    WORK / "monitor_status.json",
                    dict(
                        status="completed",
                        completed_checkpoints_ps=[10, 15],
                        config_sha256=config_hash,
                    ),
                )
                return
            time.sleep(config["poll_seconds"])
        raise TimeoutError("Fixed72hour collection deadline reached")
    except Exception as error:
        journal(
            "outcome", f"Sidecar stopped explicitly: {type(error).__name__}: {error}"
        )
        write(
            WORK / "monitor_status.json",
            dict(
                status="failed",
                error=f"{type(error).__name__}: {error}",
                completed_checkpoints_ps=sorted(completed),
                config_sha256=config_hash,
            ),
        )
        raise


if __name__ == "__main__":
    import argparse

    logging.basicConfig(level=logging.INFO)
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("config", type=Path)
    arguments = parser.parse_args()
    main(arguments.config)
