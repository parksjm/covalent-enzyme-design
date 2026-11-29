"""Render unsmoothed coordinate and physical-space diagnosis panels."""

from __future__ import annotations

import json
from pathlib import Path

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np

from geometry import KT

HERE = Path(__file__).resolve().parent
FROZEN = HERE.parents[1] / "refresh_20261129"
COLORS = {"hard": "#b44b32", "BGP": "#236d9f"}


def main() -> None:
    """Plot fixed profiles, exact corner masses, support, and physical FES."""
    results = json.loads((HERE / "results.json").read_text())
    support = json.loads((HERE / "support_by_bin.json").read_text())
    projection = np.load(HERE / "projected_frames.npz")
    data = np.load(FROZEN / "dataset.npz")
    q, w = data["q"], projection["weights"]
    plt.rcParams.update(
        {
            "font.size": 10,
            "axes.spines.top": False,
            "axes.spines.right": False,
            "pdf.fonttype": 42,
        }
    )
    fig, axes = plt.subplots(3, 2, figsize=(13.2, 12.3), layout="constrained")
    for column, region in enumerate([(0, 0.3), (0.48, 0.615)]):
        ax = axes[0, column]
        for name in ("hard", "BGP"):
            p = results["profiles"][name]
            ax.plot(
                p["centers"],
                p["common_es_pmf"],
                "o-",
                ms=4,
                lw=1.6,
                color=COLORS[name],
                label=name if name == "hard" else "fixed BGP",
            )
        for node in results["corners"]:
            if region[0] < node["s"] < region[1] and node["turn_degrees"] > 25:
                ax.axvline(node["s"], color=".65", lw=0.8, ls=":")
                ax.text(
                    node["s"],
                    0.98,
                    f"{node['turn_degrees']:.0f}°",
                    transform=ax.get_xaxis_transform(),
                    rotation=90,
                    va="top",
                    ha="right",
                    color=".4",
                    fontsize=8,
                )
        ax.set(
            xlim=region,
            xlabel="Normalized path coordinate s",
            ylabel="Density free energy (kcal/mol)",
            title=(
                "A  Early feature: persists under fixed BGP"
                if column == 0
                else "B  Mid-path maximum: coordinate-sensitive"
            ),
        )
        selected = []
        for p in results["profiles"].values():
            selected.extend(
                [
                    f
                    for x, f in zip(p["centers"], p["common_es_pmf"], strict=True)
                    if f is not None and region[0] < x < region[1]
                ]
            )
        ax.set_ylim(min(selected) - 0.4, max(selected) + 0.7)
        ax.legend(frameon=False, loc="lower right")
        ax = axes[1, column]
        for name in ("hard", "BGP"):
            table = support[name]
            ax.semilogy(
                [v["center"] for v in table],
                [v["ess"] for v in table],
                "o-",
                ms=3,
                color=COLORS[name],
                label=name + " frame-weight ESS",
            )
        ax.set(
            xlim=region,
            xlabel="Normalized path coordinate s",
            ylabel="Frame-weight ESS",
            title=(
                "C  Weight support; temporal independence not implied"
                if column == 0
                else "D  Mid-path support and clipping point masses"
            ),
        )
        twin = ax.twinx()
        table = support["hard"]
        twin.plot(
            [v["center"] for v in table],
            [v.get("exact_corner_fraction", 0) for v in table],
            "s:",
            color=".35",
            ms=3,
            lw=1,
            label="hard exact-corner mass fraction",
        )
        twin.set(ylim=(0, 1), ylabel="Exact-corner fraction of bin mass")
        ax.legend(frameon=False, fontsize=8, loc="upper left")
    ex = np.arange(-2.5, 3.0001, 0.1)
    ey = np.arange(-2.5, 3.0001, 0.1)
    ix = np.searchsorted(ex, q[:, 0], side="right") - 1
    iy = np.searchsorted(ey, q[:, 1], side="right") - 1
    valid = (ix >= 0) & (ix < len(ex) - 1) & (iy >= 0) & (iy < len(ey) - 1)
    flat = ix[valid] * (len(ey) - 1) + iy[valid]
    shape = (len(ex) - 1, len(ey) - 1)
    mass = np.bincount(flat, weights=w[valid], minlength=np.prod(shape)).reshape(shape)
    square = np.bincount(flat, weights=w[valid] ** 2, minlength=np.prod(shape)).reshape(
        shape
    )
    fes = np.full(shape, np.nan)
    good = mass > 0
    fes[good] = -KT * np.log(mass[good] / results["es_mass"])
    ess = np.zeros(shape)
    ess[good] = mass[good] ** 2 / square[good]
    config = json.loads((FROZEN / "analysis_request.json").read_text())["config"]
    path = np.array(config["path_3cv_A"])
    for column in range(2):
        ax = axes[2, column]
        image = ax.pcolormesh(
            ex,
            ey,
            fes.T,
            cmap="viridis",
            vmin=0,
            vmax=30,
            shading="flat",
            rasterized=True,
        )
        ax.plot(path[:, 0], path[:, 1], ".-", c="white", ms=3, lw=0.7, alpha=0.85)
        ax.scatter(
            q[projection["es_mask"], 0][::40],
            q[projection["es_mask"], 1][::40],
            s=0.8,
            c="white",
            alpha=0.15,
            rasterized=True,
        )
        ax.set(
            xlabel=r"$q_{acyl}$ (Å)",
            ylabel=r"$q_{act}$ (Å)",
            title=(
                "E  Physical 2D density: early region"
                if column == 0
                else "F  Physical 2D density: reaction region"
            ),
        )
        ax.set_xlim((-2, -0.65) if column == 0 else (-1.6, 1.1))
        ax.set_ylim((-1.5, 0.55) if column == 0 else (-0.5, 1.9))
        fig.colorbar(
            image,
            ax=ax,
            label="Cell free energy vs same E–S mass (kcal/mol)",
            fraction=0.04,
        )
    fig.suptitle(
        "Relay PMF coordinate diagnosis · frozen 122 histories / 135,200 observations\nSame global MBAR weights; no density smoothing, no new fit, no lambda selection",
        fontsize=15,
    )
    fig.supxlabel(
        "A–B: −kT ln[p(s) × 0.025 / P(E–S contact basin)]. E–F: −kT ln[P(0.1 Å × 0.1 Å cell) / P(E–S)].\nDifferent coordinate densities carry different Jacobians. Blank cells have zero sampled support; maps are unsmoothed point estimates.",
        fontsize=9,
    )
    for suffix in ("png", "pdf"):
        fig.savefig(HERE / f"coordinate_geometry_diagnosis.{suffix}", dpi=220)
    plt.close(fig)
    np.savez_compressed(
        HERE / "physical_2d_fes.npz",
        q_acyl_edges=ex,
        q_act_edges=ey,
        mass=mass,
        ess=ess,
        free_energy=fes,
    )
    fig, axes = plt.subplots(1, 2, figsize=(12.5, 4.8), layout="constrained")
    sensitivity = json.loads((HERE / "fixed_grid_sensitivity.json").read_text())
    for ax, region in zip(axes, [(0, 0.3), (0.48, 0.615)], strict=True):
        for name in ("hard", "BGP"):
            for row in sensitivity[name]:
                ax.plot(
                    row["centers"],
                    row["pmf"],
                    color=COLORS[name],
                    alpha=0.45,
                    lw=0.9,
                    marker=".",
                    ms=3,
                )
        ax.set(
            xlim=region,
            ylim=((-1, 6) if region[0] == 0 else (20, 25)),
            xlabel="s",
            ylabel="Native-reference density PMF (kcal/mol)",
        )
    fig.suptitle(
        "Fixed grids only: Δs = 0.0125, 0.025, 0.05; edge shifts 0 and Δs/2\nOrange: hard; blue: fixed BGP. Point diagnostics; no uncertainty transferred between grids."
    )
    fig.savefig(HERE / "fixed_grid_sensitivity.png", dpi=200)


if __name__ == "__main__":
    main()
