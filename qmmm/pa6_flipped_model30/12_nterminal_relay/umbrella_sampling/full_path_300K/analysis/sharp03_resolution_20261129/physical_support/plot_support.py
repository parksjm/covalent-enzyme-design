"""Print-quality unsmoothed physical support and projection-conditioned ownership."""

from __future__ import annotations

import json
from pathlib import Path

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
from matplotlib.colors import LogNorm

HERE = Path(__file__).resolve().parent
plt.rcParams.update(
    {
        "font.size": 13,
        "axes.titlesize": 14,
        "axes.labelsize": 14,
        "pdf.fonttype": 42,
        "legend.fontsize": 10,
    }
)
KT = 0.00198720425864083 * 300


def save(fig: plt.Figure, name: str) -> None:
    """Export matching raster and vector figures."""
    for suffix in ("png", "pdf"):
        fig.savefig(HERE / f"{name}.{suffix}", dpi=240, bbox_inches="tight")
    plt.close(fig)


def draw_profile(ax: plt.Axes, row: dict, label: str, **kwargs: object) -> None:
    """Show observed conditional ownership with gaps preserved as missing."""
    edges = np.array(row["edges"])
    fraction = np.array([np.nan if x is None else x for x in row["Nalpha_fraction"]])
    ax.plot((edges[:-1] + edges[1:]) / 2, fraction, label=label, **kwargs)


def main() -> None:
    """Read authoritative numerical evidence and render unsmoothed grids."""
    a = np.load(HERE / "joint_support.npz")
    r = json.loads((HERE / "results.json").read_text())
    fig, axes = plt.subplots(1, 3, figsize=(18, 5.5), constrained_layout=True)
    key = "predelivery_0.1"
    xe, ye = a[f"{key}_xe"], a[f"{key}_ye"]
    density = a[f"{key}_density"]
    free = np.full_like(density, np.nan)
    m = density > 0
    free[m] = -KT * np.log(density[m] / density[m].max())
    for ax, z, title, clabel, kw in (
        (
            axes[0],
            free,
            "A  Conditional physical-coordinate density",
            "Relative F (kcal mol$^{-1}$)",
            {"vmin": 0, "vmax": 20, "cmap": "viridis_r"},
        ),
        (
            axes[1],
            np.ma.masked_equal(a[f"{key}_counts"], 0),
            "B  Raw support",
            "Observation count",
            {"norm": LogNorm(1, a[f"{key}_counts"].max()), "cmap": "magma"},
        ),
        (
            axes[2],
            np.ma.masked_equal(a[f"{key}_ess"], 0),
            "C  Weight support",
            "Weight ESS (correlated frames)",
            {"norm": LogNorm(1, max(2, a[f"{key}_ess"].max())), "cmap": "magma"},
        ),
    ):
        image = ax.pcolormesh(xe, ye, z.T, shading="flat", rasterized=True, **kw)
        fig.colorbar(image, ax=ax, label=clabel, shrink=0.84)
        nodes = a["reference_nodes"]
        for outside, color, label in (
            (False, "#00A6D6", "Reference: qdel < −1 Å"),
            (True, "#C51B7D", "Reference: qdel ≥ −1 Å"),
        ):
            ref = nodes.copy()
            ref[(nodes[:, 2] >= -1) != outside] = np.nan
            ax.plot(ref[:, 0], ref[:, 1], color=color, lw=1.7, label=label)
        ax.legend(loc="lower left", fontsize=8)
        ax.axhline(0, color="#00A6D6", ls="--", lw=1.5)
        ax.set(xlabel="$q_{acyl}$ (Å)", ylabel="$q_{act}$ (Å)", title=title)
    fig.suptitle(
        "Early activation domain: $q_{del} < -1$ Å; unchanged common-fit weights",
        fontsize=17,
    )
    fig.text(
        0.01,
        -0.045,
        "0.1 Å rectangular bins; white = unobserved. F is −kBT ln density in dq_acyl dq_act; q_del marginalized. No smoothing, barrier or convergence claim.",
        fontsize=11,
    )
    save(fig, "physical_activation_joint_support")
    fig, axes = plt.subplots(2, 2, figsize=(14, 11), constrained_layout=True)
    for ax, key, ylabel, title in (
        (
            axes[0, 0],
            "s_act",
            "$q_{act}$ (Å)",
            "A  BGP projection aliases proton states",
        ),
        (
            axes[0, 1],
            "s_distance",
            "Distance to reference nodes (Å)",
            "B  Native HG1 owner varies off the reference",
        ),
    ):
        image = ax.pcolormesh(
            a[f"{key}_xe"],
            a[f"{key}_ye"],
            a[f"{key}_Nalpha_fraction"].T,
            cmap="coolwarm",
            vmin=0,
            vmax=1,
            shading="flat",
            rasterized=True,
        )
        fig.colorbar(image, ax=ax, label="Weighted HG1-on-Nα fraction", shrink=0.85)
        ax.axvline(0.3, color="black", ls=":", lw=1)
        ax.set(
            xlabel="True BGP progress, s", ylabel=ylabel, title=title, xlim=(0.2, 0.4)
        )
    for key, label in (
        ("all", "All samples"),
        ("physical_pre_delivery", "$q_{acyl}<−0.8$, $q_{del}<−1$"),
        ("physical_distance_below_0.5", "Above + reference distance <0.5 Å"),
        ("physical_distance_below_1.0", "Above + reference distance <1 Å"),
        ("acyl_-1.75_-1.25_del_below_-1", "$−1.75≤q_{acyl}<−1.25$, $q_{del}<−1$"),
    ):
        draw_profile(axes[1, 0], r["domains"][key]["ownership_profile"], label, lw=1.9)
    for width in ("0.0025", "0.005", "0.01", "0.025", "0.05"):
        draw_profile(
            axes[1, 1],
            r["binwidth_sensitivity"][width],
            f"Δs = {width}",
            marker=".",
            ms=3,
            lw=1.6,
        )
    for ax, title in (
        (axes[1, 0], "C  Physical-domain conditioning changes the crossover"),
        (axes[1, 1], "D  Binwidth sensitivity; unchanged data and weights"),
    ):
        ax.axvline(0.3, color="black", ls=":", lw=1)
        ax.set(
            xlabel="True BGP progress, s",
            ylabel="Weighted HG1-on-Nα fraction",
            title=title,
            xlim=(0.2, 0.4),
            ylim=(-0.03, 1.03),
        )
        ax.legend(loc="upper left")
        ax.grid(alpha=0.2)
    fig.suptitle(
        "The sharp s≈0.30 population switch is conditional on the projection",
        fontsize=17,
    )
    fig.text(
        0.01,
        -0.025,
        "143,200 observations / 146 histories; all original common-fit weights. Native owner = nearest heavy atom. No fitted smoothing or omitted production samples.",
        fontsize=11,
    )
    save(fig, "conditional_HG1_ownership")
    fig, axes = plt.subplots(1, 2, figsize=(14, 5), constrained_layout=True)
    original = r["domains"]["all"]["ownership_profile"]
    for ax in axes:
        draw_profile(ax, original, "Original 146-history weights", lw=3, color="black")
    for group in ("attack_tail", "activation_grid33", "reactant_boundary6", "main57"):
        row = r["leave_group_out_fixed_weights"][group]
        draw_profile(axes[0], row["ownership_profile"], f"Omit {group}", lw=1.6)
    for name, row in r["fixed_acyl_intact_details"]["profiles"].items():
        edges = np.array(row["edges_A"])
        free = np.array(
            [np.nan if x is None else x for x in row["relative_F_kcal_mol"]]
        )
        axes[1].plot(
            (edges[:-1] + edges[1:]) / 2, free, label=f"Δqact = {name} Å", lw=1.7
        )
    axes[0].set(
        xlabel="True BGP progress, s",
        ylabel="Weighted HG1-on-Nα fraction",
        title="A  Leave-group-out diagnostic only",
        ylim=(-0.03, 1.03),
        xlim=(0.2, 0.4),
    )
    # Remove ownership profiles from the physical-coordinate panel.
    axes[1].lines[0].remove()
    axes[1].set(
        xlabel="$q_{act}$ (Å)",
        ylabel="Conditional relative F (kcal mol$^{-1}$)",
        title="B  Fixed acyl, intact amide: physical proton density",
        xlim=(-1.4, 1.4),
    )
    delta = r["fixed_acyl_intact_details"]["basin_probabilities"][
        "committed_geometry_1.3A"
    ]["deltaG_NalphaH_minus_OH_kcal_mol"]
    axes[1].text(
        0.03,
        0.95,
        f"−1.75 ≤ qacyl < −1.25 Å; qdel < −1 Å; C–N < 1.6 Å\nΔG(NαH − OH) = {delta:.2f} kcal mol⁻¹ (geometric basins)",
        transform=axes[1].transAxes,
        va="top",
        fontsize=10,
    )
    for ax in axes:
        ax.legend()
        ax.grid(alpha=0.2)
    fig.text(
        0.01,
        -0.045,
        "No leave-group-out refits: each curve conditions the original common-fit weights. Physical F: unsmoothed 0.05/0.1 Å bins; point estimates only, no CIs. No global barrier claim.",
        fontsize=10,
    )
    save(fig, "diagnostic_conditioning_sensitivity")


if __name__ == "__main__":
    main()
