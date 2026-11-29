"""Publish an uncluttered view of the already verified full overlap matrix."""

from pathlib import Path

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
from matplotlib.colors import LogNorm


def main() -> None:
    """Render the retained 122-history permutation without recomputing overlap."""
    here = Path(__file__).resolve().parent
    data = np.load(here / "overlap_progress_ordered.npz")
    np.testing.assert_array_equal(
        data["ordered"][
            np.ix_(np.argsort(data["permutation"]), np.argsort(data["permutation"]))
        ],
        data["raw"],
    )
    fig, ax = plt.subplots(figsize=(9, 8))
    image = ax.imshow(
        np.ma.masked_less_equal(data["ordered"], 0),
        cmap="viridis",
        norm=LogNorm(vmin=1e-7, vmax=1),
        interpolation="nearest",
    )
    ticks = np.arange(0, 122, 20)
    ax.set(
        xticks=ticks,
        yticks=ticks,
        xlabel="History rank by median measured s",
        ylabel="History rank by median measured s",
    )
    ax.tick_params(labelsize=12)
    ax.xaxis.label.set_size(13)
    ax.yaxis.label.set_size(13)
    bar = fig.colorbar(image, ax=ax, fraction=0.046, pad=0.04)
    bar.set_label("Directed MBAR overlap", fontsize=13)
    bar.ax.tick_params(labelsize=12)
    fig.suptitle(
        "Full overlap matrix: latest accepted 122 histories", fontsize=17, y=0.97
    )
    fig.text(
        0.5,
        0.92,
        "139,200 retained frames · identical measured-progress order on both axes",
        ha="center",
        fontsize=11,
    )
    fig.text(
        0.12,
        0.035,
        "All 122 × 122 entries retained; connected graph. Color scale: 10⁻⁷–1; zero entries masked.\nOrdering is for display; connectivity does not establish equilibration or sampling convergence.",
        fontsize=10,
    )
    fig.subplots_adjust(left=0.12, right=0.88, bottom=0.16, top=0.87)
    for suffix in ("png", "pdf"):
        path = (
            here.parents[2]
            / "plots"
            / f"relay_progress_ordered_overlap_latest122_20261129_1424_matrix_only.{suffix}"
        )
        if path.exists():
            raise FileExistsError(path)
        fig.savefig(path, dpi=220)
    plt.close(fig)


if __name__ == "__main__":
    main()
