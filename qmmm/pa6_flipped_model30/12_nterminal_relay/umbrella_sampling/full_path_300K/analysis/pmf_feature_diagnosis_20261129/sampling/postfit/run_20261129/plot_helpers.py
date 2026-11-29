"""Plot full physical cells using the retained physical_charts.py conventions."""

from __future__ import annotations

from collections import defaultdict
from pathlib import Path

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
from matplotlib.colors import LogNorm


def figures(charts: dict, windows: list, output: Path) -> None:
    """Show raw probability/support and observed center distributions without a floor."""
    fig, axes = plt.subplots(3, 2, figsize=(12, 13), layout="constrained")
    for column, (name, chart) in enumerate(charts.items()):
        x, y = chart["q_acyl_edges"], chart["second_edges"]
        occupied = chart["mass"] > 0
        for row, key in enumerate(("mass", "free_energy", "ess")):
            values = np.ma.masked_where(~occupied, chart[key])
            if key == "free_energy":
                axes[row, column].pcolormesh(
                    x,
                    y,
                    np.where(chart["low_ess"], 1, np.nan).T,
                    cmap="Greys",
                    vmin=0,
                    vmax=4,
                )
                values = np.ma.masked_where(chart["ess"] < 20, chart[key])
            kwargs = {"norm": LogNorm()} if key in ("mass", "ess") else {}
            image = axes[row, column].pcolormesh(
                x, y, values.T, shading="flat", **kwargs
            )
            axes[row, column].set(
                xlabel="q_acyl (Å)",
                ylabel=name + " (Å)",
                title=f"{name}: {key}; "
                + (
                    "gray ESS<20, white zero"
                    if key == "free_energy"
                    else "all occupied cells"
                ),
            )
            fig.colorbar(image, ax=axes[row, column])
    fig.suptitle(
        "Conditional physical-coordinate populations; fixed0.1Å cells / same ES definition\n"
        "No interpolation or free-energy floor; weight ESS is not convergence"
    )
    fig.savefig(output / "physical_probability_support.png", dpi=180)
    fig.savefig(output / "physical_probability_support.pdf")
    plt.close(fig)
    groups = defaultdict(list)
    for row in windows:
        groups[tuple(row["center"] + row["force_constants"])].append(row)
    fig, axes = plt.subplots(
        int(np.ceil(len(groups) / 4)),
        4,
        figsize=(14, 3 * np.ceil(len(groups) / 4)),
        squeeze=False,
    )
    for ax, (key, members) in zip(axes.flat, groups.items(), strict=False):
        for member in members:
            ax.stairs(
                member["qdel_hist_mass"],
                member["qdel_edges"],
                label=member["state_id"].split("/")[-1],
            )
        ax.axvline(key[1], color="k", ls="--", lw=0.8)
        ax.set(
            title=f"qacyl={key[0]:g}; qdel={key[1]:g}; kdel={key[3]:g}",
            xlabel="q_del (Å)",
            ylabel="Biased bin fraction",
        )
        ax.legend(fontsize=6)
    fig.tight_layout()
    fig.savefig(output / "actual_center_histograms.png", dpi=180)
    fig.savefig(output / "actual_center_histograms.pdf")
    plt.close(fig)
