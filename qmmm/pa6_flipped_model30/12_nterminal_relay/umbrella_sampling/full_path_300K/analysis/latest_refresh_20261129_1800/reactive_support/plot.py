"""Render unchanged-coordinate endpoint/rise diagnostics and conditional support."""

from __future__ import annotations

import json
from pathlib import Path

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
from matplotlib.colors import LogNorm


HERE = Path(__file__).resolve().parent


def main() -> None:
    """Publish conditional density support and descriptive, unsmoothed figures."""
    r = json.loads((HERE / "results.json").read_text())
    a = np.load(HERE / "frames.npz")
    q, w, s = a["q"], a["weights"], a["s"]
    # Fixed physical grids preserve all observed extents. No interpolation.
    se = np.linspace(0, 1, 41)
    out = {}
    for name, x in [("activation", q[:, 1]), ("acyl", q[:, 0]), ("delivery", q[:, 2])]:
        xe = np.arange(
            np.floor(x.min() / 0.1) * 0.1, np.ceil(x.max() / 0.1) * 0.1 + 0.10001, 0.1
        )
        mass = np.histogram2d(s, x, bins=(se, xe), weights=w)[0]
        square = np.histogram2d(s, x, bins=(se, xe), weights=w * w)[0]
        counts = np.histogram2d(s, x, bins=(se, xe))[0]
        ess = np.divide(mass * mass, square, out=np.zeros_like(mass), where=square > 0)
        conditional = np.divide(
            mass,
            mass.sum(axis=1)[:, None],
            out=np.zeros_like(mass),
            where=mass.sum(axis=1)[:, None] > 0,
        )
        out.update(
            {
                name + "_edges": xe,
                name + "_mass": mass,
                name + "_ess": ess,
                name + "_counts": counts,
                name + "_conditional": conditional,
            }
        )
    np.savez_compressed(HERE / "conditional_support.npz", s_edges=se, **out)
    rows = r["bins"]
    centers = np.array([x["center"] for x in rows])
    plt.rcParams.update(
        {
            "font.size": 12,
            "axes.spines.top": False,
            "axes.spines.right": False,
            "pdf.fonttype": 42,
            "savefig.bbox": "tight",
        }
    )
    fig, axes = plt.subplots(2, 2, figsize=(14, 9), constrained_layout=True)
    ax = axes[0, 0]
    ax.plot(centers, [x["pmf_kcal_mol"] for x in rows], color="#1967b3", lw=2)
    ax.axvspan(0.25, 0.375, color="#e6a23c", alpha=0.17)
    ax.set(
        xlabel="Smooth BGP progress, s",
        ylabel="ΔF relative to first bin (kcal/mol)",
        title="A  The early rise survives smooth projection",
        xlim=(0, 1),
    )
    ax.text(
        0.98,
        0.04,
        "139,200 frames / 122 histories\nPoint estimate; matching uncertainty pending",
        transform=ax.transAxes,
        ha="right",
        fontsize=10,
    )
    ax = axes[0, 1]
    mask = centers <= 0.4
    for key, label, color in [
        ("r_c_og1", "C–OG1", "#e69138"),
        ("r_c_n", "C–N substrate", "#31865b"),
        ("r_og1_hg1", "OG1–HG1", "#1967b3"),
        ("r_nalpha_hg1", "Nα–HG1", "#984ea3"),
    ]:
        stats = np.array([x["distances_A"][key]["p10_median_p90"] for x in rows])
        ax.plot(centers[mask], stats[mask, 1], label=label, color=color)
        ax.fill_between(
            centers[mask], stats[mask, 0], stats[mask, 2], color=color, alpha=0.12
        )
    ax.axvspan(0.25, 0.375, color="#e6a23c", alpha=0.12)
    ax.set(
        xlabel="Smooth BGP progress, s",
        ylabel="Distance (Å)",
        xlim=(0, 0.4),
        title="B  Bond and proton distances resolve the early rise",
    )
    ax.legend(ncol=2, fontsize=10)
    ax = axes[1, 0]
    stats = np.array([x["gradient_norm_per_A"]["p10_median_p90"] for x in rows])
    ax.plot(centers, stats[:, 1], color="#6d4897", lw=2)
    ax.fill_between(centers, stats[:, 0], stats[:, 2], alpha=0.2, color="#6d4897")
    ax.axvspan(0.25, 0.375, color="#e6a23c", alpha=0.15)
    ax.set(
        xlabel="Smooth BGP progress, s",
        ylabel="|∇q s| (Å⁻¹)",
        yscale="log",
        xlim=(0, 1),
        title="C  The progress metric compresses endpoint ensembles",
    )
    ax.text(
        0.03,
        0.04,
        "Bands: weighted 10–90% populations, not confidence intervals",
        transform=ax.transAxes,
        fontsize=9,
    )
    ax = axes[1, 1]
    es = a["ES_contact"]
    hard = a["hard"]
    he = np.linspace(
        min(-1.0, float(np.floor(hard[es].min()))),
        max(1.0, float(np.ceil(hard[es].max()))),
        141,
    )
    ye = np.linspace(0, 1, 101)
    mass = np.histogram2d(hard[es], s[es], bins=(he, ye), weights=w[es])[0]
    mass /= mass.sum()
    img = ax.pcolormesh(
        he,
        ye,
        np.ma.masked_where(mass.T <= 0, mass.T),
        norm=LogNorm(vmin=1e-7, vmax=max(0.01, mass.max())),
        cmap="viridis",
        rasterized=True,
    )
    ax.axvline(0, color="white", ls="--", lw=1)
    ax.axvline(1, color="white", ls="--", lw=1)
    ax.set(
        xlabel="Hard projected progress (E–S contact ensemble)",
        ylabel="Smooth BGP progress, s",
        title="D  A bounded coordinate need not display an E–S minimum",
        ylim=(0, 0.4),
    )
    fig.colorbar(img, ax=ax, label="Fraction of E–S ensemble per cell")
    fig.savefig(HERE / "endpoint_early_rise_diagnosis.png", dpi=300)
    fig.savefig(HERE / "endpoint_early_rise_diagnosis.pdf")
    plt.close(fig)
    # Conditional physical support in the exact adjacent bins requested.
    support = []
    for x in rows:
        if 0.25 <= x["center"] < 0.375:
            i = int(np.argmin(abs((se[:-1] + se[1:]) / 2 - x["center"])))
            entry = {"s": x["center"]}
            for name in ("activation", "acyl", "delivery"):
                m = out[name + "_conditional"][i]
                ess = out[name + "_ess"][i]
                entry[name] = {
                    "occupied_0_1A_cells": int(np.sum(m > 0)),
                    "mass_in_cells_ESS_below_10": float(m[ess < 10].sum()),
                    "maximum_cell_fraction": float(m.max()),
                }
            support.append(entry)
    (HERE / "conditional_support.json").write_text(json.dumps(support, indent=2) + "\n")


if __name__ == "__main__":
    main()
