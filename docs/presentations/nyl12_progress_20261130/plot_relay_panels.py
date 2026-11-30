"""Render unchanged frozen relay arrays as readable single-panel slide figures."""

from __future__ import annotations

import json
import logging
from pathlib import Path

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np

HERE = Path(__file__).resolve().parent
EVIDENCE = HERE / "evidence/relay_20261130"


def read(name: str) -> dict:
    """Read one frozen evidence object."""
    return json.loads((EVIDENCE / name).read_text())


def finish(figure: plt.Figure, name: str) -> None:
    """Preserve matching raster and vector slide assets."""
    figure.tight_layout(pad=0.45)
    for suffix in ["png", "pdf"]:
        figure.savefig(HERE / "assets" / f"{name}.{suffix}", dpi=180)
    plt.close(figure)


def main() -> None:
    """Plot the canonical estimate, overlap, positions and sampling diagnostics."""
    plt.rcParams.update(
        {
            "font.family": "DejaVu Sans",
            "font.size": 25,
            "axes.spines.top": False,
            "axes.spines.right": False,
        }
    )
    point = read("point.json")
    ordered = read("ordered_overlap.json")
    assert point["states"] == 174 and point["frames"] == 151200
    x = np.linspace(0.0125, 0.9875, 40)
    fig, ax = plt.subplots(figsize=(13.5, 4.65))
    ax.plot(
        x,
        point["projections"]["BGP"]["pmf"],
        "o-",
        color="#1764B3",
        markersize=4,
        linewidth=2,
    )
    ax.set(
        xlabel="Smooth BGP path progress, s",
        ylabel="Relative PMF\n(kcal mol⁻¹)",
        xlim=(0, 1),
        ylim=(-5, 30),
    )
    ax.grid(alpha=0.15)
    finish(fig, "relay_pmf")
    ids = [s["state_id"] for s in read("request.json")["all_states"]]
    order = [ids.index(s) for s in ordered["state_ids"]]
    matrix = np.asarray(point["overlap"])[np.ix_(order, order)]
    fig, ax = plt.subplots(figsize=(12, 5.0))
    image = ax.imshow(
        np.log10(np.maximum(matrix, 1e-8)),
        origin="lower",
        vmin=-8,
        vmax=0,
        cmap="viridis",
        aspect="auto",
        extent=(-0.5, 173.5, -0.5, 173.5),
    )
    ax.set(
        xlabel="History index (physical order)",
        ylabel="History index\n(physical order)",
    )
    fig.colorbar(image, ax=ax, label="log₁₀ overlap", ticks=[-8, -6, -4, -2, 0])
    finish(fig, "relay_overlap")
    q = np.array(ordered["median_coordinates_A"])
    fig, ax = plt.subplots(figsize=(12.8, 4.8))
    image = ax.scatter(
        q[:, 0],
        q[:, 1],
        c=q[:, 2],
        s=55,
        cmap="viridis",
        edgecolors="#34414B",
        linewidths=0.4,
    )
    ax.set(xlabel="Median q_acyl (Å)", ylabel="Median q_act (Å)")
    fig.colorbar(image, ax=ax, label="Median q_del (Å)")
    ax.grid(alpha=0.15)
    finish(fig, "relay_positions")
    halves = read("temporal_halves.json")
    fig, ax = plt.subplots(figsize=(13.5, 4.65))
    for name, color in [("first", "#1764B3"), ("second", "#CE661F")]:
        ax.plot(
            x,
            halves["halves"][name]["projections"]["BGP"]["pmf"],
            color=color,
            linewidth=2.5,
            label=name.title() + " half",
        )
    ax.set(
        xlabel="Smooth BGP path progress, s",
        ylabel="Relative PMF\n(kcal mol⁻¹)",
        xlim=(0, 1),
        ylim=(-5, 30),
    )
    ax.legend(frameon=False, loc="upper left")
    ax.grid(alpha=0.15)
    finish(fig, "relay_halves")
    support = read("weighted_support.json")["bins"]
    fig, ax = plt.subplots(figsize=(13.5, 4.65))
    ax.plot(
        [b["s_center"] for b in support],
        [b["frame_weight_ESS"] for b in support],
        "o-",
        color="#008C95",
        markersize=4,
        linewidth=2,
    )
    ax.set(
        xlabel="Smooth BGP path progress, s",
        ylabel="Bin-local\nweight ESS",
        yscale="log",
        xlim=(0, 1),
    )
    ax.grid(alpha=0.15)
    finish(fig, "relay_support")
    logging.info("Rendered five panels directly from exact numerical arrays")


if __name__ == "__main__":
    logging.basicConfig(level=logging.INFO)
    main()
