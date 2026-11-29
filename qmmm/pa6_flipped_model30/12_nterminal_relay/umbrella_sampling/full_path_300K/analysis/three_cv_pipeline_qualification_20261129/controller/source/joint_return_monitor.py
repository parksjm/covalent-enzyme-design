"""Collect assigned native histories and reconstruct explicit common-prefix checkpoints."""

from __future__ import annotations

import argparse
from datetime import datetime, timezone
import json
from pathlib import Path
import subprocess
import sys
import time

from checkpoint import run_registry_checkpoint
from collection import inventories, plans
from joint_return_transport import mirror, read, validate_deployment, verify_pins
from nyl12_covalent.relay_pooled_analysis import write
from nyl12_covalent.relay_umbrella_analysis_io import digest


def journal(config: dict, phase: str, action: str) -> None:
    """Fail before dependent mutations when append-only action logging fails."""
    record = config["journal"]
    subprocess.run(
        [
            sys.executable,
            record["script"],
            "--log",
            record["log"],
            "--agent",
            record["agent"],
            "--phase",
            phase,
            "--action",
            action,
            "--permission-mode",
            "escalated",
            "--reason",
            "Authorized compact native return and explicit pooled checkpoint",
            "--rollback",
            "Preserve all native artifacts; no MD launches or process signals",
        ],
        check=True,
    )


def validate_baseline(config: dict, registry: dict) -> dict:
    """Bind the exact accepted baseline counts and both authoritative file hashes."""
    frozen = Path(config["frozen"])
    expected = config["baseline_scope"]
    mandatory = [
        config["registry"],
        str(frozen / "sources.json"),
        str(frozen / "weights.npz"),
    ]
    if not set(mandatory) <= set(config["pinned_sha256"]):
        raise ValueError("Registry and both baseline files must be explicitly pinned")
    if set(registry["baseline_sha256"]) != {"sources.json", "weights.npz"}:
        raise ValueError("Registry must bind exact baseline sources and weights")
    for name, sha in registry["baseline_sha256"].items():
        if digest(frozen / name) != sha:
            raise ValueError("Registry baseline hash differs")
    sources = read(frozen / "sources.json")
    if (
        len(sources["states"]) != expected["histories"]
        or sum(s["retained_frames"] for s in sources["states"]) != expected["frames"]
    ):
        raise ValueError("Frozen baseline history/frame count differs")
    return sources["config"]


def main(config_path: Path) -> None:
    """Run a logged immutable collector until both checkpoints or an explicit failure.

    Args:
        config_path: Explicit pinned registry, deployment, baseline and journal
            configuration. No worker process is created or signaled by this loop.
    """
    config_path = config_path.resolve(strict=True)
    config_hash = digest(config_path)
    config = read(config_path)
    if config["poll_seconds"] != 300 or not 0 < config["deadline_hours"] <= 72:
        raise ValueError("Require300s polling and a bounded deadline at most72hours")
    output = Path(config["output"])
    started, iteration = time.monotonic(), 0
    completed: set[int] = set()
    signatures: set[str] = set()
    journal(
        config, "intent", "Start compact-return controller config SHA256=" + config_hash
    )
    output.mkdir(parents=True, exist_ok=False)
    try:
        while time.monotonic() - started <= config["deadline_hours"] * 3600:
            iteration += 1
            journal(
                config, "intent", f"Compact return and validation iteration {iteration}"
            )
            if digest(config_path) != config_hash:
                raise ValueError("Immutable controller configuration changed")
            verify_pins(config["pinned_sha256"])
            registry = validate_deployment(config)
            reference = validate_baseline(config, registry)
            workers = plans(registry, reference)
            mirror(config)
            geometry, failed, progress = inventories(workers, reference)
            summary = dict(
                utc=datetime.now(timezone.utc).isoformat(),
                iteration=iteration,
                geometry=geometry,
                worker_production_ps=progress,
                failed=failed,
                expected_workers=registry["expected_workers"],
                registry_sha256=digest(Path(config["registry"])),
                sampling_converged=False,
                config_sha256=config_hash,
            )
            signature = json.dumps([geometry, failed, progress], sort_keys=True)
            if signature not in signatures:
                (output / "geometry").mkdir(exist_ok=True)
                write(output / "geometry" / f"checkpoint_{iteration:04d}.json", summary)
                signatures.add(signature)
            write(output / "geometry_latest.json", summary)
            if failed:
                raise ValueError(
                    "Terminal native/analysis failure; see geometry_latest.json"
                )
            journal(
                config,
                "outcome",
                f"Iteration {iteration}: {len(geometry)} geometry stages; production ps {sorted(progress.values())}",
            )
            if len(progress) != registry["expected_workers"]:
                raise ValueError("Progress inventory differs from registry")
            for horizon in (10, 15):
                if horizon not in completed and all(
                    ps >= horizon for ps in progress.values()
                ):
                    journal(
                        config, "intent", f"Run explicit common {horizon} ps checkpoint"
                    )
                    run_registry_checkpoint(
                        Path(config["registry"]),
                        Path(config["frozen"]),
                        output / f"production_{horizon}ps",
                        horizon,
                    )
                    completed.add(horizon)
                    journal(
                        config, "outcome", f"Completed common {horizon} ps checkpoint"
                    )
            status = dict(
                status="completed" if completed == {10, 15} else "running",
                completed_checkpoints_ps=sorted(completed),
                iteration=iteration,
                expected_workers=registry["expected_workers"],
                config_sha256=config_hash,
            )
            write(output / "monitor_status.json", status)
            if completed == {10, 15}:
                return
            time.sleep(config["poll_seconds"])
        raise TimeoutError("Bounded collection deadline reached")
    except Exception as error:
        journal(
            config,
            "outcome",
            f"Controller failed explicitly: {type(error).__name__}: {error}",
        )
        write(
            output / "monitor_status.json",
            dict(
                status="failed",
                error=f"{type(error).__name__}: {error}",
                completed_checkpoints_ps=sorted(completed),
                config_sha256=config_hash,
            ),
        )
        raise


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("config", type=Path)
    main(parser.parse_args().config)
