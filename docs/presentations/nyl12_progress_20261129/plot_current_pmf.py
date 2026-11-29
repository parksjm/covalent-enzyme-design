"""Render exact qualified PMF arrays at readable presentation dimensions."""

from __future__ import annotations

import hashlib
import json
import logging
from pathlib import Path

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np

HERE = Path(__file__).resolve().parent
ROOT = HERE.parents[2]
WORK = (
    ROOT
    / "qmmm/pa6_flipped_model30/12_nterminal_relay/umbrella_sampling/full_path_300K/analysis/latest122_review_20261129_1424"
)


def main() -> None:
    """Plot unchanged bin estimates and optional exact matching intervals."""
    source = WORK / "point.json"
    point = json.loads(source.read_text())
    request = json.loads((WORK / "analysis_request.json").read_text())
    acceptance = json.loads((WORK / "acceptance.json").read_text())
    assert point["states"] == 122 and point["frames"] == 139200
    assert acceptance["connected"] and acceptance["native_parity_validated"]
    # This source freeze is explicitly point-only until the final build review.
    plt.rcParams.update({"font.family": "DejaVu Sans", "font.size": 24})
    figure, axis = plt.subplots(figsize=(14, 4.8))
    for name, color, label in [
        ("hard", "#C43D3D", "Hard nearest-segment"),
        ("BGP", "#1764B3", "Fixed smooth BGP"),
    ]:
        edges = (
            np.array(request["config"]["s_bin_edges"])
            if name == "hard"
            else np.linspace(0, 1, 41)
        )
        centers = (edges[:-1] + edges[1:]) / 2
        values = np.array(point["projections"][name]["pmf"], float)
        axis.plot(
            centers, values, "o-", color=color, markersize=4, linewidth=2, label=label
        )
    axis.set(
        xlabel="Normalized path progress, s",
        ylabel="Relative PMF\n(kcal mol⁻¹)",
        ylim=(-3, 31),
        xlim=(-0.16, 1.15),
    )
    axis.tick_params(labelsize=22)
    axis.legend(frameon=False, fontsize=22, loc="upper left")
    axis.grid(alpha=0.15)
    axis.spines[["top", "right"]].set_visible(False)
    figure.tight_layout(pad=0.5)
    for suffix in ["png", "pdf"]:
        figure.savefig(HERE / "assets" / f"current_pmf_slide.{suffix}", dpi=180)
    plt.close(figure)
    (HERE / "evidence/pmf_slide_acceptance.json").write_text(
        json.dumps(
            {
                "source": str(source),
                "source_sha256": hashlib.sha256(source.read_bytes()).hexdigest(),
                "states": 122,
                "frames": 139200,
                "unchanged_point_values": True,
                "matching_ci": False,
                "sampling_converged": False,
            },
            indent=2,
        )
        + "\n"
    )
    logging.info("Rendered presentation PMF from exact frozen arrays")


if __name__ == "__main__":
    logging.basicConfig(level=logging.INFO)
    main()
