"""Regenerate current same-pool progress diagnostics without changing chronology."""

from __future__ import annotations

import json
import logging
from pathlib import Path
import subprocess
import sys

import matplotlib.pyplot as plt
from distances import render
from matrix import POOL, PLOTS, WORK, context, save_json, table
from ordered_data import half_indices
from panels import adjacent, histograms, save, support
from nyl12_covalent.relay_pooled_estimator import make_projections, point
from nyl12_covalent.relay_umbrella_analysis_io import digest

ROOT = Path("/data/jpc/covalent-enzyme-design")


def journal(phase: str, action: str) -> None:
    """Append required provenance or fail before dependent analysis."""
    subprocess.run(
        [
            sys.executable,
            str(ROOT / "scripts/record_agent_action.py"),
            "--log",
            str(ROOT / "output_agent_actions/20261021.jsonl"),
            "--agent",
            "relay_progress_ordered_diagnostics",
            "--phase",
            phase,
            "--action",
            action,
            "--permission-mode",
            "escalated",
            "--reason",
            "Approved same frozen122 pool diagnostic refresh, preserving native sample chronology",
            "--rollback",
            "Retain derivative outputs; no source sampling/fullpoint/CI changes",
        ],
        check=True,
        capture_output=True,
        text=True,
    )


def temporal_halves(source: dict, cache: dict) -> None:
    """Reuse existing chronological half algorithm for exactly two point refits."""
    halves = {}
    for name, late in [("early", False), ("late", True)]:
        journal(
            "intent",
            f"One global MBAR {name} chronological-half point refit; no bootstrap",
        )
        ids = half_indices(cache["counts"], late)
        data = dict(
            source,
            q=cache["q"][ids],
            counts=cache["counts"] // 2,
            bootstrap_eligible=False,
        )
        halves[name] = point(data)[0]
        save_json(WORK / f"temporal_half_{name}.json", halves[name])
        journal("outcome", f"Completed {name} chronological-half point refit")
    defs = make_projections(cache["q"], source["config"])
    fig, ax = plt.subplots(figsize=(11, 6), constrained_layout=True)
    x = (defs["hard"]["edges"][:-1] + defs["hard"]["edges"][1:]) / 2
    full = json.loads((POOL / "point.json").read_text())
    ax.plot(
        x,
        full["projections"]["hard"]["pmf"],
        label="All retained observations",
        color="black",
    )
    for name in halves:
        ax.plot(
            x,
            halves[name]["projections"]["hard"]["pmf"],
            label=f"{name.capitalize()} half within every history",
        )
    ax.set(
        xlabel="Projected path progress, s",
        ylabel="ΔF (kcal mol⁻¹)",
        title="Within-history chronological halves; same native bias/bin/reference\nTemporal sensitivity, not a convergence certificate or CI",
    )
    ax.legend()
    save(fig, "temporal_halves")
    table(
        PLOTS / "relay_progress_ordered_temporal_halves_20261129.csv",
        [
            dict(
                s=float(v),
                full=full["projections"]["hard"]["pmf"][i],
                early=halves["early"]["projections"]["hard"]["pmf"][i],
                late=halves["late"]["projections"]["hard"]["pmf"][i],
            )
            for i, v in enumerate(x)
        ],
    )
    save_json(
        PLOTS / "relay_progress_ordered_temporal_halves_20261129.json",
        dict(
            refits=2,
            selection="Chronological first/last half independently within each retained history; no progress sorting",
            connected={name: r["connected"] for name, r in halves.items()},
            counts_per_history=(cache["counts"] // 2).tolist(),
            sampling_converged=False,
        ),
    )


def main() -> None:
    """Publish all current ordered diagnostics then verify immutable input hashes."""
    journal(
        "intent",
        "Start ranked full122 neighbor/histogram/support/distance/CV/half diagnostics",
    )
    protected = {
        str(POOL / n): digest(POOL / n)
        for n in ["point.json", "weights.npz", "dataset.npz", "sources.json"]
    }
    source, fit, cache, s, order, medians = context()
    adjacent(source, fit, cache, order, medians)
    histograms(source, cache, s, order)
    support(source, fit, cache, s)
    journal(
        "outcome",
        "Published ranked adjacency, both raw-grid diagnostics, fixed-bin histograms and exact PMF support",
    )
    journal(
        "intent",
        "Read all122 native CSV histories for direct-distance and CV distributions",
    )
    render(source, cache, s)
    journal(
        "outcome",
        "Published native-validated five reactive-distance and three-CV distribution panels",
    )
    temporal_halves(source, cache)
    for path, expected in protected.items():
        if digest(Path(path)) != expected:
            raise ValueError("Frozen primary artifact changed")
    manifest = json.loads((WORK / "source_manifest_retry.json").read_text())
    for path, expected in manifest.items():
        if digest(Path(path)) != expected:
            raise ValueError("Pinned diagnostic source changed")
    acceptance = dict(
        process_complete=True,
        states=122,
        retained_frames=135200,
        ordering="Window median measured projected s; canonical stateID exact ties",
        statistical_chronology="Native within-history times preserved; never sorted by progress",
        primary_PMF_weights_bitwise_unchanged=True,
        protected_sha256=protected,
        new_MBAR_refits=2,
        new_bootstrap_refits=0,
        sampling_converged=False,
        source_manifest_sha256=digest(WORK / "source_manifest_retry.json"),
    )
    save_json(WORK / "bundle_acceptance.json", acceptance)
    save_json(PLOTS / "relay_progress_ordered_bundle_20261129.json", acceptance)
    journal(
        "outcome",
        "Completed current same122 diagnostic bundle; primary artifacts hash-identical; exactly2half refits,zero extraCI",
    )
    logging.info("Completed full122 ordered diagnostic bundle")


if __name__ == "__main__":
    logging.basicConfig(level=logging.INFO)
    try:
        main()
    except Exception as error:
        journal("outcome", f"Ordered diagnostic bundle failed explicitly: {error!r}")
        raise
