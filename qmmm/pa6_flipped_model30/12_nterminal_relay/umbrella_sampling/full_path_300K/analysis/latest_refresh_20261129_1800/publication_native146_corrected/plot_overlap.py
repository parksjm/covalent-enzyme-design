"""Display one unchanged full overlap matrix ordered by observed progress."""

from __future__ import annotations

import csv
import hashlib
import json
import shutil
from pathlib import Path

import matplotlib.pyplot as plt
import numpy as np
from matplotlib.colors import LogNorm


def publish_overlap(
    point: dict, cached: object, hard: np.ndarray, here: Path, campaign: Path
) -> None:
    """Publish the full matrix and recomputed neighbors after one permutation.

    Args:
        point: Qualified point fit containing the unmodified overlap matrix.
        cached: Matching cached coordinates and per-history sample counts.
        hard: Hard progress for exactly these cached observations.
        here: Isolated publication output directory.
        campaign: Parent scientific campaign directory.
    """
    raw = np.array(point["overlap"], float)
    counts = cached["counts"]
    assert raw.shape == (146, 146) and len(hard) == int(counts.sum()) == 143200
    boundaries = np.r_[0, np.cumsum(counts)]
    medians = np.array(
        [
            np.median(hard[lo:hi])
            for lo, hi in zip(boundaries[:-1], boundaries[1:], strict=True)
        ]
    )
    order = np.argsort(medians, kind="stable")
    ordered = raw[np.ix_(order, order)]
    reverse = np.argsort(order)
    np.testing.assert_array_equal(ordered[np.ix_(reverse, reverse)], raw)
    np.testing.assert_allclose(ordered.sum(axis=1), raw.sum(axis=1)[order], atol=1e-14)
    np.testing.assert_allclose(
        np.sort_complex(np.linalg.eigvals(ordered)),
        np.sort_complex(np.linalg.eigvals(raw)),
        atol=1e-10,
    )
    source = json.loads((here.parent / "sources.json").read_text())
    labels = [x["state_id"] for x in source["states"]]
    matrix_hash = hashlib.sha256(raw.tobytes()).hexdigest()
    report = here / "overlap_acceptance.json"
    if report.exists():
        assert json.loads(report.read_text())["raw_matrix_sha256"] == matrix_hash
        return
    np.savez_compressed(
        here / "overlap_progress_ordered.npz",
        raw=raw,
        ordered=ordered,
        permutation=order,
        medians=medians,
    )
    rows = []
    for rank, index in enumerate(order):
        row = dict(
            rank=rank,
            original_index=int(index),
            state_id=labels[index],
            median_s=float(medians[index]),
        )
        if rank < 145:
            nxt = order[rank + 1]
            row.update(
                next_state_id=labels[nxt],
                overlap_forward=float(raw[index, nxt]),
                overlap_reverse=float(raw[nxt, index]),
            )
        else:
            row.update(next_state_id=None, overlap_forward=None, overlap_reverse=None)
        rows.append(row)
    with (here / "overlap_order_and_neighbors.csv").open("w") as handle:
        writer = csv.DictWriter(handle, fieldnames=list(rows[0]))
        writer.writeheader()
        writer.writerows(rows)
    fig, axes = plt.subplots(
        1, 2, figsize=(14, 7), gridspec_kw={"width_ratios": [1.1, 1]}
    )
    image = axes[0].imshow(
        np.ma.masked_less_equal(ordered, 0),
        cmap="viridis",
        norm=LogNorm(vmin=1e-7, vmax=1),
        interpolation="nearest",
    )
    fig.colorbar(
        image, ax=axes[0], fraction=0.046, pad=0.04, label="Directed MBAR overlap"
    )
    ticks = np.arange(0, 146, 20)
    ticklabels = [f"{i}\ns={medians[order[i]]:.2f}" for i in ticks]
    axes[0].set(
        xticks=ticks,
        yticks=ticks,
        xticklabels=ticklabels,
        yticklabels=ticklabels,
        xlabel="History rank by observed median hard s",
        ylabel="History rank by observed median hard s",
        title="Full 146 × 146 overlap; BGP median order",
    )
    ranks = np.arange(145)
    axes[1].plot(
        ranks, ordered[ranks, ranks + 1], color="#1764b3", label="Rank i → i+1"
    )
    axes[1].plot(
        ranks, ordered[ranks + 1, ranks], color="#c43d3d", label="Rank i+1 → i"
    )
    axes[1].set(
        yscale="log",
        xlabel="Adjacent pair rank in the displayed order",
        ylabel="Directed adjacent overlap",
        title="Actual adjacent pairs after permutation",
    )
    axes[1].set_ylim(bottom=1e-10)
    axes[1].legend(frameon=False)
    axes[1].grid(alpha=0.2)
    fig.suptitle(
        "Latest accepted 146 histories · 143,200 frames\nSame fitted matrix; axes ordered by observed median BGP progress",
        fontsize=16,
    )
    fig.text(
        0.08,
        0.035,
        "Both axes use the identical permutation; raw history order, matrix entries, row sums and eigenvalues are preserved.\nAll 24 newcontrols contribute accepted5–10ps production; 28 three-CV histories remain ineligible. Connectivity alone does not establish sampling convergence.\nAll history labels and exact directed neighbor values are in overlap_order_and_neighbors.csv; zeros are masked in the heatmap.",
        fontsize=10,
    )
    fig.subplots_adjust(left=0.08, right=0.98, bottom=0.22, top=0.82, wspace=0.4)
    stem = "relay_progress_ordered_overlap_latest146_20261129_1800"
    for suffix in ("png", "pdf"):
        path = here / f"{stem}.{suffix}"
        destination = campaign / "plots" / path.name
        if destination.exists():
            raise FileExistsError(destination)
        fig.savefig(path, dpi=220)
        shutil.copy2(path, destination)
    plt.close(fig)
    report.write_text(
        json.dumps(
            dict(
                states=146,
                frames=143200,
                raw_matrix_sha256=matrix_hash,
                same_axis_permutation=True,
                entries_exactly_preserved=True,
                row_sums_preserved=True,
                eigenvalues_preserved=True,
                chronological_source_order_unchanged=True,
                sampling_converged=False,
            ),
            indent=2,
        )
        + "\n"
    )
