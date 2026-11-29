"""Plot exact frozen pool support and newly adjacent ranked-window metrics."""

from __future__ import annotations

import json

import matplotlib.pyplot as plt
import numpy as np
from matrix import PLOTS, WORK, save_json, table
from ordered_data import extend_grid, ranked_pairs, raw_histograms


def save(fig: plt.Figure, stem: str) -> None:
    """Publish a uniquely dated raster and vector plot without smoothing."""
    for ext in ("png", "pdf"):
        fig.savefig(PLOTS / f"relay_progress_ordered_{stem}_20261129.{ext}", dpi=180)
    plt.close(fig)


def adjacent(
    source: dict, point: dict, cache: dict, order: np.ndarray, medians: np.ndarray
) -> None:
    """Recompute new neighbor pairs on historical and bounds-extended grids."""
    config = json.loads((WORK / "fixed_grid.json").read_text())
    grid = [np.asarray(x) for x in config["grid_edges"]]
    full = extend_grid(grid, cache["q"])
    ids = [state["state_id"] for state in source["states"]]
    results = {}
    fig, axes = plt.subplots(
        3, 1, figsize=(28, 15), sharex=True, constrained_layout=True
    )
    for name, edges, color in [
        ("historical_fixed_grid", grid, "#cc6677"),
        ("current_full_coverage", full, "#4477aa"),
    ]:
        hist, outside = raw_histograms(cache["q"], cache["counts"], edges)
        rows = ranked_pairs(order, np.asarray(point["overlap"]), medians, ids, hist)
        table(PLOTS / f"relay_progress_ordered_neighbors_{name}_20261129.csv", rows)
        results[name] = dict(
            pairs=rows,
            grid_edges=[x.tolist() for x in edges],
            outside_fraction_by_source=outside.tolist(),
            cell_widths=[float(x[1] - x[0]) for x in edges],
            denominator="All retained native rows; out-of-grid mass not renormalized",
        )
        axes[1].scatter(
            np.arange(1, 122),
            [r["raw3CV_histogram_intersection"] for r in rows],
            label=name,
            color=color,
            s=15,
        )
    rows = results["current_full_coverage"]["pairs"]
    x = np.arange(1, 122)
    axes[0].scatter(
        x, [r["forward_Oij"] for r in rows], label="Forward Oij", marker="^", s=18
    )
    axes[0].scatter(
        x, [r["reverse_Oji"] for r in rows], label="Reverse Oji", marker="v", s=18
    )
    axes[0].set(
        ylabel="Directed MBAR overlap",
        title="Actual newly adjacent pairs after measured-median-progress ranking; unconnected observations",
    )
    axes[1].set(ylabel="Raw3CV histogram intersection")
    axes[2].scatter(
        np.arange(1, 123),
        np.asarray(results["historical_fixed_grid"]["outside_fraction_by_source"])[
            order
        ],
        s=15,
    )
    axes[2].set(
        ylabel="Historical-grid outside fraction",
        xlabel="Ranked window / preceding adjacent pair",
    )
    labels = [
        f"{k + 1}: {source['states'][i]['state_id']}\ns={medians[i]:.3f}"
        for k, i in enumerate(order)
    ]
    axes[2].set_xticks(np.arange(1, 123), labels, rotation=90, fontsize=4.8)
    for ax in axes[:2]:
        ax.legend()
    save(fig, "neighbors")
    save_json(WORK / "ranked_neighbor_metrics.json", results)
    save_json(
        PLOTS / "relay_progress_ordered_neighbors_20261129.json",
        dict(
            states=122,
            pairs=121,
            historical_grid_source=config["source"],
            historical_max_outside_fraction=float(
                max(results["historical_fixed_grid"]["outside_fraction_by_source"])
            ),
            fullcoverage_max_outside_fraction=float(
                max(results["current_full_coverage"]["outside_fraction_by_source"])
            ),
            fullcoverage_rule="Bounds extended only; original origin/cell widths and all old edges retained",
            sampling_converged=False,
        ),
    )


def histograms(source: dict, cache: dict, s: np.ndarray, order: np.ndarray) -> None:
    """Display projected-s distributions using frozen PMF edges and rank colors."""
    edges = np.asarray(source["config"]["s_bin_edges"])
    centers = (edges[:-1] + edges[1:]) / 2
    partitions = np.split(s, np.cumsum(cache["counts"])[:-1])
    fig, ax = plt.subplots(figsize=(17, 17))
    colors = plt.get_cmap("turbo")(np.linspace(0, 1, len(order)))
    for rank, i in enumerate(order):
        h = np.histogram(partitions[i], bins=edges)[0] / len(partitions[i])
        ax.plot(
            centers,
            h,
            color=colors[rank],
            lw=0.7,
            label=f"{rank + 1:03d} {source['states'][i]['state_id']}",
        )
    ax.set(
        xlabel="Projected path progress, s",
        ylabel="Within-history retained-frame fraction per fixed bin",
        title="All 122 window distributions; legend/colors sorted by median measured s",
    )
    ax.legend(ncols=4, loc="upper center", bbox_to_anchor=(0.5, -0.08), fontsize=5.5)
    fig.subplots_adjust(bottom=0.53, top=0.95, left=0.08, right=0.98)
    save(fig, "window_histograms")


def support(source: dict, point: dict, cache: dict, s: np.ndarray) -> None:
    """Reuse original PMF/ESS exactly and add raw-frame/window contributions."""
    edges = np.asarray(source["config"]["s_bin_edges"])
    centers = (edges[:-1] + edges[1:]) / 2
    bins = np.searchsorted(edges, s, side="right") - 1
    state_index = np.repeat(np.arange(122), cache["counts"])
    contributors = [
        int(len(np.unique(state_index[bins == i]))) for i in range(len(centers))
    ]
    p = point["projections"]["hard"]
    fig, axes = plt.subplots(
        5, 1, figsize=(11, 12), sharex=True, constrained_layout=True
    )
    for ax, values, label, log in zip(
        axes,
        [
            p["pmf"],
            p["counts"],
            p["ESS"],
            contributors,
            p["maximum_frame_weight_fraction"],
        ],
        [
            "ΔF (kcal mol⁻¹)",
            "Raw retained frames",
            "Kish weight ESS",
            "Contributing histories",
            "Largest frame fraction",
        ],
        [False, True, True, False, False],
        strict=True,
    ):
        ax.plot(centers, values, marker=".", lw=1)
        if log:
            ax.set_yscale("log")
        ax.set_ylabel(label)
    axes[-1].set_xlabel("Projected path progress, s")
    axes[0].set_title(
        "Exact full122 PMF and support; unchanged frozen bins/reference/weights\nPoint estimate; sampling convergence unresolved"
    )
    save(fig, "pmf_support")
    table(
        PLOTS / "relay_progress_ordered_bin_support_20261129.csv",
        [
            dict(
                s=float(x),
                pmf_kcal_mol=p["pmf"][i],
                raw_frames=p["counts"][i],
                weight_ESS=p["ESS"][i],
                contributing_histories=contributors[i],
                maximum_frame_weight_fraction=p["maximum_frame_weight_fraction"][i],
            )
            for i, x in enumerate(centers)
        ],
    )
