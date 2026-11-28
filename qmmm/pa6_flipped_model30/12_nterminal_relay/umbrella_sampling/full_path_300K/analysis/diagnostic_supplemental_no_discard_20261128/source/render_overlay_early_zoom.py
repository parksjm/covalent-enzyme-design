"""Render unsmoothed matched discard sensitivity with unchanged bins/reference."""

from __future__ import annotations
import csv
import json
import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
from prepare_inputs import WORK, SOURCE, save


def main() -> None:
    """Show full profile and early inset with explicit diagnostic labels."""
    reference = json.loads((SOURCE / "sources.json").read_text())["config"]
    edges = np.asarray(reference["s_bin_edges"])
    x = (edges[:-1] + edges[1:]) / 2
    curves = [
        ("A", "Recommended discard", SOURCE / "point.json", "tab:blue"),
        ("B", "All supplemental production", WORK / "B/point.json", "tab:orange"),
        ("C", "Including six new targeted runs", WORK / "C/point.json", "tab:red"),
    ]
    plt.rcParams.update(
        {"font.size": 15, "axes.spines.top": False, "axes.spines.right": False}
    )
    fig, axes = plt.subplots(
        1,
        2,
        figsize=(16, 7),
        gridspec_kw={"width_ratios": [1.8, 1]},
        constrained_layout=True,
    )
    rows = []
    maximum = {}
    for key, label, path, color in curves:
        if not path.exists():
            continue
        p = json.loads(path.read_text())
        hard = p["projections"]["hard"]
        y = np.asarray(hard["pmf"], float)
        maximum[key] = {
            "maximum_kcal_mol": float(np.nanmax(y)),
            "maximum_s": float(x[np.nanargmax(y)]),
            "frames": p["frames"],
            "histories": p["states"],
        }
        for ax in axes:
            ax.plot(x, y, color=color, lw=2, label=f"{label} ({p['frames']:,} frames)")
        rows.extend(
            {
                "variant": key,
                "s": float(s),
                "pmf_kcal_mol": hard["pmf"][i],
                "weight_ESS": hard["ESS"][i],
                "largest_frame_weight": hard["maximum_frame_weight_fraction"][i],
                "retained_count": hard["counts"][i],
            }
            for i, s in enumerate(x)
        )
    axes[0].set(xlim=(-0.05, 1.10), ylabel="Free energy relative to E–S (kcal mol⁻¹)")
    axes[0].legend(loc="upper left", fontsize=10)
    axes[1].set(xlim=(0, 0.35), ylim=(-0.8, 12), title="Early-region diagnostic")
    for ax in axes:
        ax.set_xlabel("Projected path progress, s")
        ax.grid(alpha=0.18)
    fig.suptitle("Discard sensitivity diagnostic — 80 ps original windows", fontsize=19)
    fig.supxlabel(
        "Original windows: initial 5 ps discard unchanged. B/C: retain all supplemental production after actual equilibration. No CIs or convergence claim.",
        fontsize=10,
    )
    for ext in ("png", "pdf"):
        fig.savefig(WORK / f"discard_sensitivity_overlay.{ext}", dpi=190)
    plt.close(fig)
    save(
        WORK / "overlay_summary.json",
        dict(
            curves=maximum,
            same_edges_and_ES_reference=True,
            diagnostic_only=True,
            sampling_converged=False,
            CI_computed=False,
        ),
    )
    with (WORK / "overlay_bins.csv").open("w") as handle:
        writer = csv.DictWriter(handle, fieldnames=list(rows[0]))
        writer.writeheader()
        writer.writerows(rows)


if __name__ == "__main__":
    main()
