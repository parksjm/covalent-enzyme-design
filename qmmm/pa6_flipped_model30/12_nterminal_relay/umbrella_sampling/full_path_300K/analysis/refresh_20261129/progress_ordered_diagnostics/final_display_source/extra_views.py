"""Raw actual-progress views and chronology-preserving per-window summaries."""

from __future__ import annotations

import json
import logging
import time

import matplotlib.pyplot as plt
import numpy as np
from matrix import PLOTS, WORK, context, save_json, table
from panels import save
from run_bundle import journal
from nyl12_covalent.reaction_distance_stats import (
    DISTANCES,
    LABELS,
    distribution_diagnostics,
)
from nyl12_covalent.relay_pooled_estimator import make_projections


def main() -> None:
    """Wait for current distance arrays, then publish unchanged fullpool views."""
    journal(
        "intent",
        "Prepare actual-perframe progress plots and native-time window summaries",
    )
    deadline = time.monotonic() + 72 * 3600
    while not (WORK / "distance_arrays.npz").exists():
        state = json.loads(
            (WORK / "bundle_display_index_retry_job/status.json").read_text()
        )
        if state["exit_status"] is not None:
            raise RuntimeError("Upstream ended without distance arrays")
        if time.monotonic() > deadline:
            raise TimeoutError("Distance-array wait expired")
        time.sleep(20)
    source, point, cache, s, order, medians = context()
    data = np.load(WORK / "distance_arrays.npz")
    display = np.argsort(s, kind="stable")
    if np.any(np.diff(s[display]) < 0):
        raise ValueError("Display progress sort failed")
    for name, keys, labels in [
        ("reaction_distances_actual_frames", list(DISTANCES), list(LABELS)),
        (
            "CV_actual_frames",
            ["q_acyl_A", "q_act_A", "q_del_A"],
            ["q_acyl", "q_act", "q_del"],
        ),
    ]:
        fig, axes = plt.subplots(
            len(keys),
            1,
            figsize=(12, 3 * len(keys)),
            sharex=True,
            constrained_layout=True,
        )
        for ax, key, label in zip(axes, keys, labels, strict=True):
            ax.scatter(
                s[display],
                data[key][display],
                s=0.3,
                alpha=0.025,
                rasterized=True,
                color="#274b8b",
            )
            ax.set_ylabel(label + " (Å)")
        axes[0].set_title(
            "All 135,200 native observations versus ACTUAL per-frame projected s\nPoints globally sorted for display only; native statistical chronology unchanged"
        )
        axes[-1].set_xlabel("Projected path progress, s")
        save(fig, name)
    offsets = np.r_[0, np.cumsum(cache["counts"])]
    rows = []
    for rank, i in enumerate(order, 1):
        for key in [*DISTANCES, "q_acyl_A", "q_act_A", "q_del_A"]:
            values = data[key][offsets[i] : offsets[i + 1]]
            rows.append(
                dict(
                    rank=rank,
                    state_id=source["states"][i]["state_id"],
                    median_measured_s=float(medians[i]),
                    observable=key,
                    n=len(values),
                    mean=float(values.mean()),
                    std=float(values.std()),
                    minimum=float(values.min()),
                    maximum=float(values.max()),
                    first5ps_mean=float(values[:100].mean()),
                    last5ps_mean=float(values[-100:].mean()),
                    **distribution_diagnostics(values, values[:100], values[-100:]),
                )
            )
    table(PLOTS / "relay_progress_ordered_window_summary_20261129.csv", rows)
    save_json(WORK / "window_summary.json", rows)
    definitions = make_projections(cache["q"], source["config"])
    fig, axes = plt.subplots(2, 2, figsize=(13, 9), constrained_layout=True)
    for key in ["hard", "BGP"]:
        p = definitions[key]
        x = (p["edges"][:-1] + p["edges"][1:]) / 2
        axes[0, 0].plot(x, point["projections"][key]["pmf"], label=key)
    axes[0, 0].set(
        xlabel="Named projected coordinate (distinct measures)",
        ylabel="Own-reference ΔF (kcal mol⁻¹)",
    )
    axes[0, 0].legend()
    for key, ax in [("physical_q_act", axes[0, 1]), ("initial_q_act", axes[1, 0])]:
        p = definitions[key]
        x = (p["edges"][:-1] + p["edges"][1:]) / 2
        ax.plot(x, point["projections"][key]["pmf"])
        ax.set(xlabel="q_act (Å)", ylabel="Own-reference ΔF (kcal mol⁻¹)", title=key)
    p = definitions["initial_2D"]
    z = np.asarray(point["projections"]["initial_2D"]["pmf"], float).reshape(p["shape"])
    image = axes[1, 1].pcolormesh(
        p["x_edges"], p["y_edges"], z.T, vmin=-2, vmax=20, shading="flat"
    )
    axes[1, 1].set(
        xlabel="q_act (Å)",
        ylabel="q_acyl (Å)",
        title="Initial-branch2D; same fullpool weights",
    )
    fig.colorbar(image, ax=axes[1, 1], label="Own-reference ΔF (kcal mol⁻¹)")
    fig.suptitle(
        "All 122 histories: unchanged fixed projection grids and global weights\nNo new fit; sampling convergence unresolved"
    )
    save(fig, "projection_sensitivity")
    save_json(
        PLOTS / "relay_progress_ordered_additional_views_20261129.json",
        dict(
            states=122,
            frames=len(s),
            actual_progress_sorted_for_display_only=True,
            statistical_chronology_unchanged=True,
            projection_refits=0,
            window_summary_rows=len(rows),
        ),
    )
    journal(
        "outcome",
        "Published actual-perframe five-distance/three-CV views, chronological-window summary and existing projection sensitivity",
    )
    logging.info("Extra views complete")


if __name__ == "__main__":
    logging.basicConfig(level=logging.INFO)
    main()
