"""Conditional global checkpoints for all registered accepted qdel pilots."""

from __future__ import annotations

import json
from pathlib import Path

import numpy as np

from collection import collect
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
    expected = 122 + len(workers)
    if (
        len(states) != expected
        or len(counts) != expected
        or counts.sum() != len(q)
        or np.any(counts <= 0)
        or len({s["state_id"] for s in states}) != expected
    ):
        raise ValueError("Explicit122+registered-state count closure failed")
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
            baseline_scope="Frozen122histories135200frames; not all later campaign returns",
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
            old_histories=122,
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
