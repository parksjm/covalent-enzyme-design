"""Exact mixed-bias point fitting and qualified rendering for accepted pools."""

from __future__ import annotations

import hashlib
import json
from pathlib import Path

import numpy as np

from block_cache import read_cache
from collection_contract import assemble, validate_final
from runtime import BASE
from recovery_plot import plot_full_path, plot_report
from nyl12_covalent.neb_umbrella_campaign import digest, write_json
from nyl12_covalent.relay_pooled_estimator import point


def build(config: dict, inventories: list[dict]) -> dict:
    """Build fresh from the frozen174-state baseline, never from a prior checkpoint.

    Args:
        config: Pinned native binding and baseline contract.
        inventories: Validated current native-host compact export inventories.

    Returns:
        Count-closed physical pool with unchanged independent history identities.
    """
    baseline = BASE / "baseline"
    sources = json.loads((baseline / "canonical_sources.json").read_text())
    with np.load(baseline / "pool.npz") as old:
        q, counts = old["q"].copy(), old["counts"].copy()
    jobs = []
    for inventory in inventories:
        for job in inventory["jobs"]:
            blocks = []
            for item in job["blocks"]:
                path = Path(item["path"])
                if digest(path / "cache.json") != item["cache_sha256"]:
                    raise ValueError("Cache receipt inventory changed")
                block = read_cache(path)
                if block[2]["native"] != item["native"]:
                    raise ValueError("Cache native source binding differs")
                blocks.append(block)
            jobs.append(
                dict(**{k: v for k, v in job.items() if k != "blocks"}, blocks=blocks)
            )
    data = assemble(q, sources["states"], counts, jobs)
    data["config"] = sources["config"]
    data["baseline_proofs"] = sources["proofs"]
    return data


def fit(data: dict, output: Path, label: str, expected: dict | None = None) -> dict:
    """Fit all accepted histories jointly and render the actual new point result.

    Args:
        data: Validated full canonical pool.
        output: New immutable checkpoint directory.
        label: Explicit repaired180 subset or expanded192 scope.
        expected: Final exact192 count contract, only for final checkpoint.

    Returns:
        Computational receipt; scientific convergence always remains unaccepted.
    """
    if expected is not None:
        validate_final(data, expected)
    output.mkdir(parents=True, exist_ok=False)
    report, definitions, reduced, weights = point(data)
    report["analysis_scope"] = label
    report["supplemental_horizon_ps"] = {
        "continuation_20ps": "20",
        "continuation_25ps": "25",
        "continuation_30ps": "30",
        "first_new_eligible_point_only": "available",
        "repaired180_original_subset": "30 / 15",
        "final192_all_eligible": "30 / 15",
        "source_canary": "canary",
    }[label]
    write_json(output / "point.json", report)
    np.savez_compressed(
        output / "pool.npz", q=data["q"], counts=data["counts"], logweights=weights
    )
    write_json(
        output / "canonical_sources.json",
        dict(
            states=data["states"],
            config=data["config"],
            combination_gate=data["combination_gate"],
            proofs=[*data["baseline_proofs"], *data["proofs"]],
        ),
    )
    plot_full_path(report, definitions, output)
    plot_report(report, definitions, output)
    signature = hashlib.sha256(
        json.dumps(data["production_prefixes"], sort_keys=True).encode()
    ).hexdigest()
    result = dict(
        process_complete=True,
        states=len(data["states"]),
        frames=len(data["q"]),
        scope=label,
        combination_gate=data["combination_gate"],
        source_prefix_signature=signature,
        production_prefixes=data["production_prefixes"],
        native_bias_matrix_shape=list(reduced.shape),
        all_eligible_three_CV_biases_included=True,
        prefix_replacement=True,
        once_only_discard_ps=5,
        bootstrap_eligible=data["bootstrap_eligible"],
        new_histories_included=len(data["states"]) - 174,
        sampling_converged=False,
        scientific_acceptance=False,
        conditional_CI="Pending exactfinal192 original200refit gate",
        source_sha256={
            name: digest(output / name)
            for name in ["point.json", "pool.npz", "canonical_sources.json"]
        },
    )
    write_json(output / "acceptance.json", result)
    return result
