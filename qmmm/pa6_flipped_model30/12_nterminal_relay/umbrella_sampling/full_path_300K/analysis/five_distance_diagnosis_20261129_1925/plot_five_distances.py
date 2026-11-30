"""Render the standalone native five-distance figure from authoritative bin JSON."""

from __future__ import annotations

import json
from pathlib import Path

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np

HERE = Path(__file__).resolve().parent
KEYS = ("r_og1_hg1", "r_nleave_hg1", "r_nalpha_hg1", "r_c_og1", "r_c_n")
LABELS = (
    "Thr233 OG1–HG1",
    "HG1–substrate amide N",
    "Thr233 Nα–HG1",
    "Thr233 OG1–scissile carbonyl C",
    "Scissile carbonyl C–amide N",
)
COLORS = ("#0072B2", "#D55E00", "#009E73", "#CC79A7", "#E69F00")


def main() -> None:
    """Plot five weighted means and observed 10–90% spreads, never CIs."""
    rows = json.loads((HERE / "weighted_bins.json").read_text())
    x = np.array([row["s"] for row in rows])
    plt.rcParams.update(
        {
            "font.size": 20,
            "axes.labelsize": 25,
            "axes.titlesize": 25,
            "legend.fontsize": 16,
            "pdf.fonttype": 42,
        }
    )
    fig, ax = plt.subplots(figsize=(12, 8))
    for key, label, color in zip(KEYS, LABELS, COLORS, strict=True):
        mean = [row[key]["mean"] for row in rows]
        spread = np.array([row[key]["p10_median_p90"] for row in rows])
        ax.plot(x, mean, color=color, lw=3.0, label=label)
        ax.fill_between(x, spread[:, 0], spread[:, 2], color=color, alpha=0.12)
    ax.set(
        xlabel="True BGP progress, s",
        ylabel="Distance (Å)",
        title="Five reactive distances in the native umbrella ensemble",
        xlim=(0, 1),
        ylim=(0.7, 5.4),
    )
    ax.legend(loc="upper right", framealpha=0.95)
    ax.grid(alpha=0.18)
    ax.text(
        0.98,
        0.60,
        "Sampling not converged",
        ha="right",
        transform=ax.transAxes,
        fontsize=16,
    )
    fig.subplots_adjust(bottom=0.22, top=0.91, left=0.11, right=0.98)
    fig.text(
        0.11,
        0.075,
        "Lines: MBAR-weighted means. Shading: weighted 10–90% observed spread, not CI.\n"
        "146 histories · 143,200 observations · initial 5 ps discarded once per history\n"
        "Fixed 29 Nov 18:00 pool; conditional distributions, not one kinetic trajectory.",
        fontsize=13,
        va="center",
    )
    for suffix in ("png", "pdf"):
        fig.savefig(HERE / f"five_reactive_distances_weighted.{suffix}", dpi=240)
    plt.close(fig)


if __name__ == "__main__":
    main()
