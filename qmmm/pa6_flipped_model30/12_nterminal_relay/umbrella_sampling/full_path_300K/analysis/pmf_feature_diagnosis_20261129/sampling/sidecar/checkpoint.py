"""Conditional global checkpoints for all registered accepted qdel pilots."""

from __future__ import annotations

import json
from pathlib import Path

import numpy as np

from collection import collect, plans, read
from nyl12_covalent.relay_pooled_analysis import plot_report, write
from nyl12_covalent.relay_pooled_estimator import paired_bootstrap, point
from nyl12_covalent.relay_umbrella_analysis_io import digest


def run_checkpoint(workers: list, frozen: Path, output: Path, horizon: int) -> None:
    """Refit every old/new native bias using the fixed historical projections."""
    output.mkdir(parents=True, exist_ok=False)
    sources = json.loads((frozen / "sources.json").read_text())
    new = collect(workers, sources["config"], horizon)
    old = np.load(frozen / "weights.npz")
    q = np.concatenate([old["q"], new["q"]])
    counts = np.r_[old["counts"], new["counts"]]
    states = sources["states"] + new["states"]
    baseline_states = len(sources["states"])
    baseline_frames = len(old["q"])
    expected = baseline_states + len(workers)
    if (
        len(old["counts"]) != baseline_states
        or old["counts"].sum() != baseline_frames
        or any(
            s["retained_frames"] != int(n)
            for s, n in zip(sources["states"], old["counts"], strict=True)
        )
    ):
        raise ValueError("Frozen baseline state/frame count closure failed")
    if (
        len(states) != expected
        or len(counts) != expected
        or counts.sum() != len(q)
        or np.any(counts <= 0)
        or len({s["state_id"] for s in states}) != expected
    ):
        raise ValueError("Explicit baseline+registered-state count closure failed")
    eligible = bool(np.all(counts >= 200) and np.all(counts % 100 == 0))
    if eligible != (horizon == 15):
        raise ValueError("Incorrect two5ps-block uncertainty eligibility")
    data = dict(
        q=q,
        counts=counts,
        states=states,
        config=sources["config"],
        bootstrap_eligible=eligible,
    )
    write(
        output / "request.json",
        dict(
            new_production_ps=horizon,
            frozen_sources_sha256=digest(frozen / "sources.json"),
            frozen_weights_sha256=digest(frozen / "weights.npz"),
            new_states=new["states"],
            new_proofs=new["proofs"],
            discard_once_production_ps=5,
            all_states=states,
            bootstrap_eligible=eligible,
            primary_replacement=False,
            baseline_scope=dict(
                histories=baseline_states,
                frames=baseline_frames,
                state_ids=[s["state_id"] for s in sources["states"]],
                production_horizons_ps=[
                    s["production_horizon_ps"] for s in sources["states"]
                ],
                scope="Exact explicit frozen accepted-source pool; no implicit latest discovery",
            ),
        ),
    )
    report, definitions, reduced, lw = point(data)
    write(output / "point.json", report)
    np.savez_compressed(
        output / "weights.npz",
        q=q,
        counts=counts,
        logweights=lw,
        f_k=np.array(report["f_k"]),
    )
    write(
        output / "cross_bias_acceptance.json",
        dict(
            states=expected,
            frames=len(q),
            matrix_shape=list(reduced.shape),
            finite=bool(np.isfinite(reduced).all()),
            old_bias_feature_names=[
                s["bias"]["feature_names"] for s in sources["states"]
            ],
            new_bias_feature_names=[s["bias"]["feature_names"] for s in new["states"]],
            state_counts=counts.tolist(),
            connected=report["connected"],
            silent_drops=0,
            retained_after_declared_discard=True,
        ),
    )
    plot_report(report, definitions, output)
    if not report["connected"]:
        raise ValueError("Global native-bias MBAR disconnected; no CI launch")
    if horizon == 15:
        intervals = paired_bootstrap(
            reduced, counts, definitions, chunk=100, replicates=200, workers=4
        )
        write(output / "conditional_ci.json", intervals)
        plot_report(report, definitions, output, intervals)
    write(
        output / "acceptance.json",
        dict(
            process_complete=True,
            connected=True,
            old_histories=baseline_states,
            old_frames=baseline_frames,
            new_histories=len(workers),
            frames=len(q),
            new_production_ps=horizon,
            discard_once_production_ps=5,
            conditional_200refit_CI=horizon == 15,
            sampling_converged=False,
            stationarity_not_established=True,
            primary_replacement=False,
        ),
    )


def run_registry_checkpoint(
    registry_path: Path, frozen: Path, output: Path, horizon: int
) -> None:
    """Run a separate mixed-CV checkpoint against an explicitly frozen baseline.

    Args:
        registry_path: Existing cohort registry with exact prepared hashes,
            labels, worker counts, and explicit feature_names for three-CV cohorts.
            baseline_sha256 must bind sources.json and weights.npz.
        frozen: New controller's immutable accepted baseline directory.
        output: New attempt directory, never an existing result directory.
        horizon: All registered new histories' exact10or15ps production prefix.

    Raises:
        ValueError: If baseline identities differ or worker inventory is invalid.
    """
    registry = read(registry_path)
    identities = registry["baseline_sha256"]
    if set(identities) != {"sources.json", "weights.npz"}:
        raise ValueError("Baseline registry must bind sources.json and weights.npz")
    if any(digest(frozen / name) != sha for name, sha in identities.items()):
        raise ValueError("Frozen baseline identity changed")
    sources = read(frozen / "sources.json")
    workers = plans(registry, sources["config"])
    run_checkpoint(workers, frozen, output, horizon)
    write(
        output / "registry_identity.json",
        dict(
            registry=str(registry_path.resolve()),
            registry_sha256=digest(registry_path),
            baseline_sha256=identities,
            expected_workers=registry["expected_workers"],
        ),
    )
