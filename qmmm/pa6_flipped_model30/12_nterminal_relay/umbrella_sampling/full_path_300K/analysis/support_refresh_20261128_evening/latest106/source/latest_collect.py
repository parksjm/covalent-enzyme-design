"""Latest accepted original100 plus six explicitly accepted boundary prefixes."""

from __future__ import annotations
from pathlib import Path
import numpy as np
from collect import collect, inventory
from boundary_collect import combine, registration
from nyl12_covalent.relay_pooled_sources import load_cohort


def actual_gate(counts: np.ndarray) -> bool:
    """Require two exact retained five-ps blocks in every history."""
    return bool(np.all(counts >= 200) and np.all(counts % 100 == 0))


def collect_latest(horizon: int, output: Path) -> dict:
    """Load latest accepted100 and append six without changing native inputs."""
    selected = inventory()
    old = collect(selected, output)
    new = load_cohort(
        Path(registration()["boundary_prepared"]),
        horizon,
        old["config"],
        "reactant_boundary6",
        6,
    )
    if new is None:
        raise ValueError("Accepted boundary prefix disappeared")
    result = combine(old, new, horizon)
    del result["frozen_baseline_main_horizon_ps"]
    result["actual_main_horizon_ps"] = selected["main_horizon_ps"]
    result["bootstrap_eligible"] = actual_gate(result["counts"])
    return result
