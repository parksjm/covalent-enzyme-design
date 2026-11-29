"""Publish a readable measured-rank overview preserving full matrix labels."""

from __future__ import annotations

import json
from pathlib import Path

import matplotlib.pyplot as plt
from matplotlib.colors import LogNorm
import numpy as np

WORK = Path(__file__).resolve().parent.parent
POOL = WORK.parent
PLOTS = POOL.parent.parent / "plots"


def main() -> None:
    """Retain original label-rich figure and publish rank/median overview."""
    stem = "relay_progress_ordered_overlap_20261129"
    point = json.loads((POOL / "point.json").read_text())
    ordering = json.loads((WORK / "ordering.json").read_text())
    order = np.array(ordering["permutation"])
    rows = ordering["windows"]
    matrix = np.asarray(point["overlap"])[np.ix_(order, order)]
    plt.rcParams.update({"font.size": 14})
    fig, ax = plt.subplots(figsize=(12, 10), constrained_layout=True)
    image = ax.imshow(
        matrix,
        norm=LogNorm(1e-5, 1),
        cmap="viridis",
        interpolation="none",
        aspect="equal",
    )
    ticks = np.r_[np.arange(0, 117, 10), 121]
    labels = [f"{i + 1} / {rows[i]['median_measured_s']:.2f}" for i in ticks]
    ax.set_xticks(ticks, labels, rotation=60, ha="right")
    ax.set_yticks(ticks, labels)
    ax.set(
        xlabel="Window j: rank / median projected s",
        ylabel="Window i: rank / median projected s",
        title="MBAR overlap for 122 umbrella histories",
    )
    fig.colorbar(
        image, ax=ax, fraction=0.045, pad=0.03, label="Directed overlap Oij (log scale)"
    )
    fig.suptitle(
        "135,200 retained frames · both axes ranked by median measured progress\nIdentical permutation; no refit. Full window identities in companion CSV.",
        fontsize=13,
        y=1.06,
    )
    for ext in ["png", "pdf"]:
        fig.savefig(PLOTS / f"{stem}.{ext}", dpi=180, bbox_inches="tight")
    plt.close(fig)
    acceptance = json.loads((WORK / "matrix_acceptance.json").read_text())
    acceptance["display"] = (
        "Overview ticks show rank / measured median s; exact both-axis permutation unchanged"
    )
    acceptance["full_identity_csv"] = "relay_progress_ordered_windows_20261129.csv"
    acceptance["full_label_stem"] = stem + "_full_labels"
    (PLOTS / f"{stem}.json").write_text(json.dumps(acceptance, indent=2) + "\n")


if __name__ == "__main__":
    main()
