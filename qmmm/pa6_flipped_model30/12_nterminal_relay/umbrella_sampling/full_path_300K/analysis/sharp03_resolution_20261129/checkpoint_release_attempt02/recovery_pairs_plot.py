"""Paired-start native observable overlays, explicitly point-only at10ps."""

from pathlib import Path
import numpy as np
from matplotlib.backends.backend_agg import FigureCanvasAgg
from matplotlib.figure import Figure


def plot_pairs(native: dict, output: Path) -> None:
    """Render five observable distributions for every declared opposite-start pair.

    Args:
        native: Source-bound native population and histogram report.
        output: New checkpoint artifact directory.
    """
    if not native["pairs"]:
        return
    names = ("q_act", "r_og1_hg1", "r_nalpha_hg1", "r_c_og1", "r_c_n")
    figure = Figure(figsize=(5 * len(native["pairs"]), 16), dpi=140)
    FigureCanvasAgg(figure)
    axes = figure.subplots(5, len(native["pairs"]), squeeze=False)
    for col, (pair, record) in enumerate(native["pairs"].items()):
        for row, name in enumerate(names):
            axis = axes[row, col]
            for logical, color in zip(
                record["histories"], ("#0072B2", "#D55E00"), strict=True
            ):
                h = native["histories"][logical]["observable_histograms"][name]
                edges = np.array(h["edges_A"])
                counts = np.array(h["counts"], float)
                axis.stairs(
                    counts / counts.sum(),
                    edges,
                    color=color,
                    label=logical.rsplit("_", 1)[-1],
                )
            combined = np.sum(
                [
                    native["histories"][logical]["observable_histograms"][name][
                        "counts"
                    ]
                    for logical in record["histories"]
                ],
                axis=0,
            )
            occupied = np.flatnonzero(combined)
            axis.set_xlim(
                edges[max(0, occupied.min() - 2)],
                edges[min(len(edges) - 1, occupied.max() + 3)],
            )
            axis.set_xlabel(name + " (Å)", fontsize=15)
            axis.set_ylabel("Biased probability", fontsize=13)
            overlap = record["observable_comparisons"][name]["histogram_overlap"]
            axis.set_title(f"{pair}; overlap={overlap:.2f}", fontsize=15)
            axis.legend(fontsize=11)
    figure.suptitle(
        "Opposite-start native distributions · point only · no equilibration acceptance",
        fontsize=20,
    )
    figure.tight_layout(rect=(0, 0, 1, 0.97))
    figure.savefig(output / "opposite_start_comparison.png")
    figure.savefig(output / "opposite_start_comparison.pdf")
