"""Bounded corrective collector with an independent early activation checkpoint."""

import argparse
from datetime import datetime, timezone
from pathlib import Path
import time

from joint_return_monitor import journal, validate_baseline
from joint_return_transport import read, verify_pins
from nyl12_covalent.relay_pooled_analysis import write
from nyl12_covalent.relay_umbrella_analysis_io import digest
from recovery_checkpoint import checkpoint
from recovery_io import bindings, mirror, progress


def eligible_activation(
    bound: list[tuple[str, tuple]], horizons: dict, labels: list[str]
) -> list[tuple[str, tuple]]:
    """Select the exact declared paired cohort only when every member is eligible.

    Args:
        bound: Full validated logical inventory.
        horizons: Contiguous accepted production ps by logical ID.
        labels: Explicit complete opposite-start activation pair labels.

    Returns:
        Selected exact pairs, or an empty list until every member reaches10ps.
    """
    if not labels or len(set(labels)) != len(labels):
        raise ValueError("Unique explicit activation label inventory required")
    for label in labels:
        if not label.startswith("activation_") or not label.endswith(
            ("_OG1", "_Nalpha")
        ):
            raise ValueError("Only explicit activation pair labels allowed")
        partner = label.rsplit("_", 1)[0] + (
            "_Nalpha" if label.endswith("_OG1") else "_OG1"
        )
        if partner not in labels:
            raise ValueError("Opposite-start activation pair missing")
    selected = [(logical, w) for logical, w in bound if w[1]["label"] in labels]
    if len(selected) != len(labels):
        raise ValueError("Activation labels absent or ambiguous in canonical registry")
    return selected if all(horizons[k] >= 10 for k, _ in selected) else []


def main(path: Path) -> None:
    """Run one bounded source-pinned collector without starting or signalling MD.

    Args:
        path: Immutable config with complete deployments and additional source pins.
    """
    config = read(path)
    config_sha = digest(path)
    if config["poll_seconds"] != 300 or not 0 < config["deadline_hours"] <= 72:
        raise ValueError("Require300s polling and bounded72hour maximum")
    output = Path(config["output"])
    journal(config, "intent", "Start source-bound recovery collector " + config_sha)
    output.mkdir(parents=True, exist_ok=False)
    completed, started = set(), time.monotonic()
    try:
        while time.monotonic() - started < config["deadline_hours"] * 3600:
            journal(config, "intent", "Return and validate explicit recovery sources")
            if digest(path) != config_sha:
                raise ValueError("Immutable collector configuration changed")
            verify_pins(config["pinned_sha256"])
            reference = validate_baseline(config, read(config["registry"]))
            bound = bindings(config, reference)
            mirror(config)
            failed, horizons = progress(bound, reference)
            write(
                output / "native_state.json",
                dict(
                    observed_utc=datetime.now(timezone.utc).isoformat(),
                    config_sha256=config_sha,
                    worker_production_ps=horizons,
                    failed=failed,
                    completed=sorted(completed),
                    sampling_converged=False,
                ),
            )
            if failed:
                raise ValueError(
                    "Terminal native/analysis failure; see native_state.json"
                )
            selected = eligible_activation(bound, horizons, config["activation_labels"])
            context_labels = config["activation_context_labels"]
            context = [(k, w) for k, w in bound if w[1]["label"] in context_labels]
            if len(context) != len(context_labels) or len(set(context_labels)) != len(
                context_labels
            ):
                raise ValueError("Explicit activation context inventory differs")
            if {k for k, _ in context} & {k for k, _ in selected}:
                raise ValueError(
                    "Activation context would double-count paired histories"
                )
            if not all(horizons[k] >= 10 for k, _ in context):
                selected = []
            if "activation10" not in completed and selected:
                selected = context + selected
                journal(config, "intent", "Fit explicit paired activation10ps point")
                checkpoint(
                    selected,
                    {k: 10 for k, _ in selected},
                    Path(config["frozen"]),
                    output / "activation_10ps",
                    conditional_ci=False,
                )
                completed.add("activation10")
                journal(
                    config,
                    "outcome",
                    "Paired activation10ps point completed; scientific gates unresolved",
                )
            for horizon in (10, 15):
                key = f"full{horizon}"
                if key not in completed and all(
                    v >= horizon for v in horizons.values()
                ):
                    journal(
                        config, "intent", f"Fit full52 common{horizon}ps checkpoint"
                    )
                    checkpoint(
                        bound,
                        {k: horizon for k, _ in bound},
                        Path(config["frozen"]),
                        output / f"production_{horizon}ps",
                        conditional_ci=horizon == 15,
                    )
                    completed.add(key)
                    journal(
                        config,
                        "outcome",
                        f"Full52 common{horizon}ps checkpoint complete",
                    )
            journal(
                config,
                "outcome",
                "Recovery iteration complete; checkpoints=" + str(sorted(completed)),
            )
            if completed == {"activation10", "full10", "full15"}:
                write(
                    output / "monitor_status.json",
                    dict(status="completed", completed=sorted(completed)),
                )
                return
            write(
                output / "monitor_status.json",
                dict(status="running", completed=sorted(completed)),
            )
            time.sleep(config["poll_seconds"])
        raise TimeoutError("Bounded corrective collection deadline reached")
    except Exception as error:
        journal(
            config,
            "outcome",
            f"Recovery collector failed: {type(error).__name__}: {error}",
        )
        write(
            output / "monitor_status.json",
            dict(status="failed", error=str(error), completed=sorted(completed)),
        )
        raise


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("config", type=Path)
    main(parser.parse_args().config)
