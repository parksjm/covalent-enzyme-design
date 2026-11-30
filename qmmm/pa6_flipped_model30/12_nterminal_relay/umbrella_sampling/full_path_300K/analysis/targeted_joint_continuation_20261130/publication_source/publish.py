"""Render only accepted bounded relay checkpoint fits into separate local figures."""

from __future__ import annotations

import json
from pathlib import Path
import sys
import time

import numpy as np

from recovery_plot import plot_full_path, plot_report
from nyl12_covalent.neb_umbrella_campaign import digest, write_json
from nyl12_covalent.relay_pooled_estimator import make_projections

BASE = Path(__file__).resolve().parent.parent
sys.path.insert(0, str(BASE))
from return_compact import journal  # noqa: E402


def render(pool: Path, sources: Path, point: Path, output: Path, label: str) -> None:
    """Render one existing exact fit, preserving scientific selections and weights."""
    with np.load(pool) as native:
        q = native["q"].copy()
    config = json.loads(sources.read_text())["config"]
    report = json.loads(point.read_text())
    if report["frames"] != len(q):
        raise ValueError("Point/coordinate pool mismatch")
    report["supplemental_horizon_ps"] = label
    definitions = make_projections(q, config)
    output.mkdir(parents=True, exist_ok=False)
    plot_full_path(report, definitions, output)
    plot_report(report, definitions, output)
    write_json(
        output / "acceptance.json",
        dict(
            render_complete=True,
            source_sha256={str(p): digest(p) for p in [pool, sources, point]},
            same_fit_no_reestimation=True,
            sampling_converged=False,
            scientific_acceptance=False,
        ),
    )


def main() -> None:
    """Render each returned accepted source-bound checkpoint once, within48hours."""
    started = time.monotonic()
    completed = []
    while time.monotonic() - started < 48 * 3600:
        for name in [
            "continuation_20ps",
            "continuation_25ps",
            "continuation_30ps",
            "final_all_eligible",
        ]:
            folder = BASE / "returned/checkpoints" / name
            if name in completed or not (folder / "acceptance.json").exists():
                continue
            accepted = json.loads((folder / "acceptance.json").read_text())
            if accepted["process_complete"] is not True:
                raise ValueError("Unaccepted fit")
            journal(
                "intent",
                f"Render frozen native checkpoint {name}; preserve oldcuratedfigures",
            )
            render(
                folder / "pool.npz",
                folder / "canonical_sources.json",
                folder / "point.json",
                BASE / "publication" / name,
                name,
            )
            completed.append(name)
            journal(
                "outcome",
                f"Rendered {name} PNG/PDF fromsamepointfit; samplingnotconverged",
            )
        write_json(
            BASE / "publication_state.json",
            dict(completed=completed, sampling_converged=False),
        )
        if "final_all_eligible" in completed:
            return
        time.sleep(300)
    raise TimeoutError("Publication48hourbudget reached")


if __name__ == "__main__":
    main()
