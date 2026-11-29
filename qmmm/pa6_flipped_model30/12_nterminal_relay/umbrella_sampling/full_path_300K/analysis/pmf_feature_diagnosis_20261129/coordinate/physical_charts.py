"""Plot both chemical coordinate charts with complete frozen-pool coverage."""

from __future__ import annotations

import json
from pathlib import Path

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
from matplotlib.colors import LogNorm

from geometry import KT, weighted_quantiles

HERE = Path(__file__).resolve().parent
FROZEN = HERE.parents[1] / "refresh_20261129"


def main() -> None:
    """Retain all cells numerically and distinguish low support in both charts."""
    data = np.load(HERE / "projected_frames.npz")
    q = np.load(FROZEN / "dataset.npz")["q"]
    w = data["weights"]
    results = json.loads((HERE / "results.json").read_text())
    es_mass = results["es_mass"]
    ex = np.round(np.arange(-3, 2.20001, 0.1), 8)
    charts = {
        "activation_addition": (1, np.round(np.arange(-1.5, 1.80001, 0.1), 8)),
        "proton_delivery": (2, np.round(np.arange(-3.9, 2.10001, 0.1), 8)),
    }
    summary = {
        "es_mass": es_mass,
        "reference": "-kT ln[P(0.1A x 0.1A cell)/P_ES]; common operational ES contact/proton mask",
        "ess_display_threshold": 20,
        "ess_limitation": "frame-weight ESS is not temporal or sampling convergence",
        "charts": {},
    }
    fig, axes = plt.subplots(2, 2, figsize=(13, 10), layout="constrained")
    plt.rcParams.update({"pdf.fonttype": 42, "font.size": 10})
    for column, (name, (component, ey)) in enumerate(charts.items()):
        ix = np.searchsorted(ex, q[:, 0], side="right") - 1
        iy = np.searchsorted(ey, q[:, component], side="right") - 1
        valid = (ix >= 0) & (ix < len(ex) - 1) & (iy >= 0) & (iy < len(ey) - 1)
        shape = (len(ex) - 1, len(ey) - 1)
        flat = ix[valid] * (len(ey) - 1) + iy[valid]
        mass = np.bincount(flat, weights=w[valid], minlength=np.prod(shape)).reshape(
            shape
        )
        square = np.bincount(
            flat, weights=w[valid] ** 2, minlength=np.prod(shape)
        ).reshape(shape)
        count = np.bincount(flat, minlength=np.prod(shape)).reshape(shape)
        occupied = mass > 0
        ess = np.zeros(shape)
        ess[occupied] = mass[occupied] ** 2 / square[occupied]
        fes = np.full(shape, np.nan)
        fes[occupied] = -KT * np.log(mass[occupied] / es_mass)
        low = occupied & (ess < 20)
        np.savez_compressed(
            HERE / f"physical_chart_{name}.npz",
            q_acyl_edges=ex,
            second_edges=ey,
            mass=mass,
            count=count,
            ess=ess,
            free_energy=fes,
        )
        summary["charts"][name] = {
            "total_frames": len(q),
            "outside_frames": int((~valid).sum()),
            "outside_mass": float(w[~valid].sum()),
            "occupied_cells": int(occupied.sum()),
            "low_ess_cells": int(low.sum()),
            "low_ess_mass": float(mass[low].sum()),
            "edges_A": [ex.tolist(), ey.tolist()],
        }
        label = r"$q_{act}$ (Å)" if component == 1 else r"$q_{del}$ (Å)"
        ax = axes[0, column]
        ax.pcolormesh(
            ex,
            ey,
            np.where(low, 1.0, np.nan).T,
            cmap="Greys",
            vmin=0,
            vmax=4,
            shading="flat",
            rasterized=True,
        )
        image = ax.pcolormesh(
            ex,
            ey,
            np.where(ess >= 20, fes, np.nan).T,
            cmap="viridis",
            vmin=-2,
            vmax=30,
            shading="flat",
            rasterized=True,
        )
        ax.set(
            xlabel=r"$q_{acyl}$ (Å)",
            ylabel=label,
            title=name.replace("_", " ").capitalize() + " · cell free energy",
        )
        fig.colorbar(
            image, ax=ax, label="kcal/mol vs same E–S basin mass", fraction=0.04
        )
        ax = axes[1, column]
        image = ax.pcolormesh(
            ex,
            ey,
            np.where(occupied, ess, np.nan).T,
            cmap="magma",
            norm=LogNorm(1, 1000),
            shading="flat",
            rasterized=True,
        )
        ax.set(
            xlabel=r"$q_{acyl}$ (Å)",
            ylabel=label,
            title="Weight support in identical physical cells",
        )
        fig.colorbar(image, ax=ax, label="Frame-weight ESS", fraction=0.04)
        for row in range(2):
            axes[row, column].set_xlim(ex[0], ex[-1])
            axes[row, column].set_ylim(ey[0], ey[-1])
    fig.suptitle(
        "Chemical coordinate charts · every frozen frame included\n122 histories / 135,200 observations; same global MBAR weights; 0.1 Å bins",
        fontsize=15,
    )
    fig.supxlabel(
        "Top panels: gray cells have weight ESS < 20; white cells have no observed support. All unmasked values are retained in NPZ.\nNo interpolation or density smoothing. These are conditional point estimates, not a converged PMF or validated rate barrier.",
        fontsize=10,
    )
    for extension in ("png", "pdf"):
        fig.savefig(HERE / f"physical_chemical_charts.{extension}", dpi=220)
    config = json.loads((FROZEN / "analysis_request.json").read_text())["config"]
    path = np.array(config["path_3cv_A"])
    summary["node20_detour_A"] = float(
        np.linalg.norm(path[20] - path[19]) + np.linalg.norm(path[21] - path[20])
    )
    summary["node19_to21_direct_A"] = float(np.linalg.norm(path[21] - path[19]))
    summary["hard_endpoint_mass"] = {
        "below_0": float(w[data["hard"] < 0].sum()),
        "above_1": float(w[data["hard"] > 1].sum()),
    }
    details = []
    for center in [
        0.0625,
        0.1125,
        0.1625,
        0.2625,
        0.2875,
        0.5125,
        0.5375,
        0.5625,
        0.5875,
    ]:
        use = (data["hard"] >= center - 0.0125) & (data["hard"] < center + 0.0125)
        segments = (
            np.bincount(data["segment"][use], weights=w[use], minlength=len(path) - 1)
            / w[use].sum()
        )
        details.append(
            {
                "center": center,
                "physical_q_weighted_mean_A": np.average(
                    q[use], axis=0, weights=w[use]
                ).tolist(),
                "physical_q_p10_p50_p90_A": [
                    weighted_quantiles(q[use, i], w[use]) for i in range(3)
                ],
                "segment_weight_fractions": segments.tolist(),
            }
        )
    summary["hard_selected_bins"] = details
    (HERE / "physical_chart_acceptance.json").write_text(
        json.dumps(summary, indent=2) + "\n"
    )


if __name__ == "__main__":
    main()
