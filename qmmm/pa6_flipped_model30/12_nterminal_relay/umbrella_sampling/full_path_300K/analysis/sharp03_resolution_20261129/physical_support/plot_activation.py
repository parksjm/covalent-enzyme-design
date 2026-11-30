"""Standalone conditional physical proton-coordinate free-energy figure."""

from __future__ import annotations

import json
from pathlib import Path

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np

HERE = Path(__file__).resolve().parent


def main() -> None:
    """Render accepted fixed-domain densities without recomputing any estimate."""
    result = json.loads((HERE / "results.json").read_text())
    details = result["fixed_acyl_intact_details"]
    plt.rcParams.update({"font.size": 13, "axes.labelsize": 15, "pdf.fonttype": 42})
    fig, ax = plt.subplots(figsize=(10, 7))
    fig.subplots_adjust(bottom=0.28, top=0.87, left=0.12, right=0.97)
    for width, row in details["profiles"].items():
        edges = np.array(row["edges_A"])
        free = np.array(
            [np.nan if x is None else x for x in row["relative_F_kcal_mol"]]
        )
        ax.plot(
            (edges[1:] + edges[:-1]) / 2,
            free,
            lw=2.4,
            label=f"Unsmoothed bins: {width} Å",
        )
    ax.set(
        xlabel="$q_{act}$ (Å)",
        ylabel="Conditional relative F (kcal mol$^{-1}$)",
        xlim=(-1.4, 1.4),
        ylim=(-0.3, 15.3),
    )
    ax.grid(alpha=0.2)
    ax.legend(loc="lower right", fontsize=12)
    delta = details["basin_probabilities"]["committed_geometry_1.3A"][
        "deltaG_NalphaH_minus_OH_kcal_mol"
    ]
    ax.text(
        0.03,
        0.96,
        f"Conditional basin ΔG(NαH − OH) = +{delta:.2f} kcal mol⁻¹",
        transform=ax.transAxes,
        va="top",
        fontsize=13,
    )
    fig.suptitle(
        "Proton transfer is uphill within the sampled reactant domain",
        fontsize=17,
        y=0.97,
    )
    fig.text(
        0.12,
        0.18,
        "$q_{act}=r(\\mathrm{OG1},\\mathrm{HG1})-r(\\mathrm{N}\\alpha,\\mathrm{HG1})$; 300 K.",
        fontsize=12,
    )
    fig.text(
        0.12,
        0.135,
        "Domain D: −1.75 ≤ q_acyl < −1.25 Å; q_del < −1 Å; C–N_leave < 1.6 Å.",
        fontsize=12,
    )
    fig.text(
        0.12,
        0.09,
        "F = −kBT ln p(q_act | D), shifted per histogram minimum. All 34,936 qualifying frames.",
        fontsize=11,
    )
    fig.text(
        0.12,
        0.05,
        "Basin ΔG uses OH < 1.3 / NαH > 1.5 Å and reverse geometric basins; independent of F maxima.",
        fontsize=10,
    )
    fig.text(
        0.12,
        0.015,
        "Unchanged common-fit weights. Point estimates only; no CIs. No global activation-barrier claim.",
        fontsize=11,
    )
    for suffix in ("png", "pdf"):
        fig.savefig(
            HERE / f"conditional_activation_free_energy.{suffix}",
            dpi=250,
            bbox_inches="tight",
        )
    plt.close(fig)


if __name__ == "__main__":
    main()
