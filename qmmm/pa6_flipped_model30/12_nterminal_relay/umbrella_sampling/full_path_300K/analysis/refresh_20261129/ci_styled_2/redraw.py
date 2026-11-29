"""Style-only redraw copied from the original completed conditional-CI source."""

from __future__ import annotations
import json
from pathlib import Path
import numpy as np

WORK = Path(__file__).resolve().parent.parent
OUT = Path(__file__).resolve().parent


def main() -> None:
    """Render stored point and interval arrays without any estimator execution."""
    metadata = json.loads((WORK / "sources.json").read_text())
    fit = json.loads((WORK / "point.json").read_text())
    intervals = json.loads((WORK / "bootstrap_100frames.json").read_text())
    from matplotlib import pyplot as plt

    edges = np.asarray(metadata["config"]["s_bin_edges"])
    centers = (edges[:-1] + edges[1:]) / 2
    fig, ax = plt.subplots(figsize=(10, 6), constrained_layout=True)
    ax.plot(centers, fit["projections"]["hard"]["pmf"], color="#274b8b")
    ax.fill_between(
        centers,
        np.asarray(intervals["hard"]["lower_95"], float),
        np.asarray(intervals["hard"]["upper_95"], float),
        alpha=0.2,
        color="#274b8b",
    )
    ax.set(
        xlabel="Projected path progress, s",
        ylabel="ΔF (kcal mol⁻¹)",
        title="All 122 histories; conditional pointwise 95% CI\n200 global MBAR refits; 5 ps blocks; sampling convergence unresolved",
    )
    for ext in ("png", "pdf"):
        fig.savefig(
            OUT / f"relay_pmf_all_supplemental_conditional_ci_20261129.{ext}", dpi=180
        )
    plt.close(fig)


if __name__ == "__main__":
    main()
