"""Native parity checked latest baseline, old boundary and attack tail pooling."""

from __future__ import annotations
import json
from pathlib import Path
import numpy as np
from collect import accepted_horizon, collect, inventory
from nyl12_covalent.relay_pooled_sources import load_cohort
from nyl12_covalent.relay_umbrella_analysis_io import digest

WORK = Path(__file__).resolve().parent.parent


def registration() -> dict:
    """Read the explicitly approved, hash pinned cohort registration."""
    return json.loads((WORK / "registration.json").read_text())


def manifest(key: str) -> tuple[Path, dict]:
    """Validate immutable native inventory before accessing its histories."""
    config = registration()
    path = Path(config[key])
    if digest(path) != config[key + "_sha256"]:
        raise ValueError("Prepared manifest changed: " + key)
    data = json.loads(path.read_text())
    labels = [w["label"] for w in data["windows"]]
    if not labels or len(set(labels)) != len(labels):
        raise ValueError("Empty or duplicate cohort history")
    return path, data


def common_horizon(key: str) -> int:
    """Return consecutive accepted production common to every declared history."""
    path, data = manifest(key)
    return min(accepted_horizon(path.parent, w["label"]) for w in data["windows"])


def ready(horizon: int) -> bool:
    """Require all new tails and existing boundary histories to be eligible."""
    if horizon not in (10, 15, 20, 25, 30):
        raise ValueError("Unauthorized tail horizon")
    return (
        all(common_horizon(c["key"]) >= horizon for c in registration()["new_cohorts"])
        and common_horizon("boundary_prepared") >= 10
    )


def actual_gate(counts: np.ndarray) -> bool:
    """Require two complete retained five ps blocks in every independent history."""
    return bool(len(counts) and np.all(counts >= 200) and np.all(counts % 100 == 0))


def combine(groups: list[dict], expected: int) -> dict:
    """Preserve native order and independent starts, rejecting duplicate sources."""
    states = [s for g in groups for s in g["states"]]
    proofs = [p for g in groups for p in g["proofs"]]
    identities = [
        next(v for k, v in p["source_sha256"].items() if k.endswith(".csv"))
        for p in proofs
    ]
    if len(states) != expected or len({s["state_id"] for s in states}) != expected:
        raise ValueError("Missing or duplicate history")
    if len(identities) != len(set(identities)):
        raise ValueError("Duplicate physical production block")
    counts = np.concatenate([g["counts"] for g in groups])
    biases = {json.dumps(s["bias"], sort_keys=True) for s in states}
    return dict(
        groups[0],
        q=np.concatenate([g["q"] for g in groups]),
        counts=counts,
        states=states,
        proofs=proofs,
        independent_histories=expected,
        unique_bias_potentials=len(biases),
        bootstrap_eligible=actual_gate(counts),
    )


def collect_tail(horizon: int, output: Path) -> dict:
    """Collect all declared sources at dynamic main and separate cohort horizons."""
    if not ready(horizon):
        raise ValueError("Required accepted native prefixes unavailable")
    selected = inventory()
    # No silently omitted original supplemental history is permissible.
    if not all(x["eligible"] for x in selected["supplemental_lineages"]):
        raise ValueError("Original baseline has ineligible supplemental history")
    old = collect(selected, output)
    groups = [old]
    expected = len(old["states"])
    if len(old["states"]) != 100:
        raise ValueError("Original 100 history baseline incomplete")
    horizons = {}
    cohorts = [
        ("boundary_prepared", "reactant_boundary6", common_horizon("boundary_prepared"))
    ]
    cohorts += [(c["key"], c["group"], horizon) for c in registration()["new_cohorts"]]
    for key, group, target in cohorts:
        path, data = manifest(key)
        result = load_cohort(path, target, old["config"], group, len(data["windows"]))
        if result is None:
            raise ValueError("Accepted native prefix disappeared")
        groups.append(result)
        expected += len(data["windows"])
        horizons[key] = target
    result = combine(groups, expected)
    expected_biases = {
        json.dumps(w["bias"], sort_keys=True) for g in groups for w in g["states"]
    }
    if result["unique_bias_potentials"] != len(expected_biases):
        raise ValueError("Bias inventory mismatch")
    return dict(
        result,
        actual_main_horizon_ps=selected["main_horizon_ps"],
        cohort_horizons_ps=horizons,
    )
