"""Bounded follower of collector acceptance; never starts or signals MD."""

import argparse
from datetime import datetime, timezone
from pathlib import Path
import shutil
import time
from zoneinfo import ZoneInfo

from canonical_merge import assemble
from joint_return_monitor import journal
from joint_return_transport import read, verify_pins
from nyl12_covalent.relay_pooled_analysis import write
from nyl12_covalent.relay_umbrella_analysis_io import digest
from recovery_checkpoint import write_checkpoint
from recovery_io import bindings, progress


def select(bound: list, horizons: dict, config: dict, full: bool) -> tuple[list, dict]:
    """Select every declared eligible history by horizon alone, preserving all pairs."""
    ids = {k for k, _ in bound}
    replacements = set(config["replacement_ids"])
    required = set(config["activation_ids"]) | replacements
    if ids != set(config["inventory_ids"]) or not required <= ids:
        raise ValueError("Declared inventory differs from native bindings")
    if set(horizons) != ids:
        raise ValueError("Progress inventory differs")
    if not all(
        horizons[k] >= (15 if full else 10) for k in (ids if full else required)
    ):
        return [], {}
    if not all(horizons[k] >= 15 for k in replacements):
        return [], {}
    selected = [(k, w) for k, w in bound if horizons[k] >= 10]
    return selected, {k: (15 if horizons[k] >= 15 else 10) for k, _ in selected}


def publish(checkpoint: Path, plots: Path, label: str) -> None:
    """Copy immutable dated figures and their source record after process acceptance."""
    acceptance = read(checkpoint / "acceptance.json")
    if acceptance["process_complete"] is not True:
        raise ValueError("Checkpoint process acceptance required")
    names = [p.name for p in checkpoint.iterdir() if p.suffix in (".png", ".pdf")]
    targets = [plots / f"canonical_{label}_{name}" for name in names]
    source = plots / f"canonical_{label}_source.json"
    if source.exists() or any(p.exists() for p in targets):
        raise ValueError("Immutable published artifact exists")
    plots.mkdir(parents=True, exist_ok=True)
    for name, target in zip(names, targets, strict=True):
        shutil.copy2(checkpoint / name, target)
    write(
        source,
        dict(
            checkpoint=str(checkpoint),
            observed_utc=datetime.now(timezone.utc).isoformat(),
            publication_date_new_york=datetime.now(ZoneInfo("America/New_York"))
            .date()
            .isoformat(),
            source_freeze=read(checkpoint / "request.json")["frozen_sha256"],
            global_states=read(checkpoint / "point.json")["states"],
            global_frames=read(checkpoint / "point.json")["frames"],
            acceptance=acceptance,
            files={str(p): digest(p) for p in targets},
            request_sha256=digest(checkpoint / "request.json"),
            global_point_sha256=digest(checkpoint / "point.json"),
            global_weights_sha256=digest(checkpoint / "weights.npz"),
            scientific_acceptance=False,
            sampling_converged=False,
        ),
    )


def cycle(config: dict, completed: set[str]) -> set[str]:
    """Validate pins, await upstream acceptance, and fit each canonical milestone once."""
    verify_pins(config["pinned_sha256"])
    upstream = Path(config["collector_results"])
    output = Path(config["output"])
    reference = read(Path(config["frozen"]) / "sources.json")["config"]
    bound = bindings(config, reference)
    failed, horizons = progress(bound, reference)
    if failed:
        raise ValueError("Native failure; canonical follower stopped")
    write(
        output / "native_state.json",
        dict(
            observed_utc=datetime.now(timezone.utc).isoformat(),
            horizons_ps=horizons,
            failed=failed,
            completed=sorted(completed),
        ),
    )
    for label, full, gate in (
        ("activation10", False, "activation_10ps"),
        ("full15", True, "production_15ps"),
    ):
        if label in completed or not (upstream / gate / "acceptance.json").exists():
            continue
        if read(upstream / gate / "acceptance.json")["process_complete"] is not True:
            raise ValueError("Upstream acceptance invalid")
        selected, exact = select(bound, horizons, config, full)
        if not selected:
            continue
        journal(config, "intent", f"Canonical {label}: exact-prefix assembly and fit")
        data = assemble(
            selected, exact, Path(config["frozen"]), set(config["replacement_ids"])
        )
        target = output / label
        write_checkpoint(
            data, selected, exact, Path(config["frozen"]), target, conditional_ci=full
        )
        write(
            target / "canonical_sources.json",
            {
                k: data[k]
                for k in (
                    "states",
                    "proofs",
                    "replacements",
                    "config",
                    "bootstrap_eligible",
                )
            },
        )
        write(
            target / "canonical_merge_acceptance.json",
            dict(
                old122_preserved=True,
                replacements=len(data["replacements"]),
                exact_prefix_equal=True,
                states=len(data["states"]),
                frames=len(data["q"]),
                horizons_ps=exact,
                full_inventory_horizons_ps=horizons,
                deferred_below10ps=[k for k, h in horizons.items() if h < 10],
                silent_drops=0,
                sampling_converged=False,
            ),
        )
        publication_date = datetime.now(ZoneInfo("America/New_York")).strftime("%Y%m%d")
        publish(target, Path(config["plots"]), f"{label}_{publication_date}")
        completed.add(label)
        journal(
            config,
            "outcome",
            f"Canonical {label} process complete; scientific gates unresolved",
        )
    return completed


def main(path: Path) -> None:
    """Run a source-pinned bounded follower after separate launch authorization."""
    config = read(path)
    identity = digest(path)
    if config["poll_seconds"] != 300 or not 0 < config["deadline_hours"] <= 72:
        raise ValueError("Require300s polling and bounded72h maximum")
    output = Path(config["output"])
    journal(config, "intent", "Start canonical follower " + identity)
    output.mkdir(parents=True, exist_ok=False)
    started, completed = time.monotonic(), set()
    try:
        while time.monotonic() - started < config["deadline_hours"] * 3600:
            if digest(path) != identity:
                raise ValueError("Follower configuration changed")
            journal(config, "intent", "Validate canonical collection and pending gates")
            completed = cycle(config, completed)
            write(
                output / "status.json",
                dict(
                    completed=sorted(completed),
                    process_state="complete" if len(completed) == 2 else "waiting",
                    sampling_converged=False,
                ),
            )
            journal(config, "outcome", "Canonical iteration " + str(sorted(completed)))
            if len(completed) == 2:
                return
            time.sleep(config["poll_seconds"])
        raise TimeoutError("Canonical follower deadline reached")
    except Exception as error:
        write(
            output / "failure.json",
            dict(error_type=type(error).__name__, error=str(error)),
        )
        journal(config, "outcome", f"Canonical follower failed: {error}")
        raise


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("config", type=Path)
    main(parser.parse_args().config)
