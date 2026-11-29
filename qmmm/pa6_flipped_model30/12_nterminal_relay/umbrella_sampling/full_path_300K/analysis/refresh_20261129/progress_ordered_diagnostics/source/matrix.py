"""Render frozen directed MBAR overlap in measured-median-progress order."""

from __future__ import annotations

import csv
import json
import logging
from pathlib import Path

import matplotlib.pyplot as plt
from matplotlib.colors import LogNorm
import numpy as np
from ordered_data import permute_overlap, rank_histories
from qualified_overlap import cache_parity
from nyl12_covalent.relay_umbrella_projection import project_path
from nyl12_covalent.relay_umbrella_analysis_io import digest

WORK = Path(__file__).resolve().parent.parent
POOL = WORK.parent
PLOTS = POOL.parent.parent / "plots"


def save_json(path: Path, value: dict | list) -> None:
    """Write authoritative finite diagnostic metadata."""
    path.write_text(json.dumps(value, indent=2, allow_nan=False) + "\n")


def table(path: Path, rows: list[dict]) -> None:
    """Write a nonempty rectangular derived evidence table."""
    with path.open("w", newline="") as stream:
        writer = csv.DictWriter(stream, fieldnames=list(rows[0]))
        writer.writeheader()
        writer.writerows(rows)


def context() -> tuple[dict, dict, dict, np.ndarray, np.ndarray, np.ndarray]:
    """Load exact point metadata and native time-ordered observation arrays."""
    source = json.loads((POOL / "sources.json").read_text())
    point = json.loads((POOL / "point.json").read_text())
    with np.load(POOL / "weights.npz") as archive:
        cache = {key: archive[key].copy() for key in archive.files}
    np.testing.assert_array_equal(cache["counts"], point["counts"])
    if len(source["states"]) != 122 or len(cache["q"]) != 135200:
        raise ValueError("Wrong frozen pool")
    s = project_path(cache["q"], np.asarray(source["config"]["path_3cv_A"]))["s"]
    ids = [state["state_id"] for state in source["states"]]
    order, medians = rank_histories(s, cache["counts"], ids)
    return source, point, cache, s, order, medians


def main() -> None:
    """Verify invariant matrix data and publish both-axis measured ordering."""
    protected = {
        str(POOL / name): digest(POOL / name)
        for name in ["point.json", "weights.npz", "dataset.npz", "sources.json"]
    }
    source, point, cache, s, order, medians = context()
    matrix = np.asarray(point["overlap"])
    plotted = permute_overlap(matrix, order)
    inverse = np.argsort(order)
    np.testing.assert_array_equal(plotted[np.ix_(inverse, inverse)], matrix)
    np.testing.assert_allclose(
        np.sort_complex(np.linalg.eigvals(plotted)),
        np.sort_complex(np.linalg.eigvals(matrix)),
        atol=1e-12,
        rtol=1e-10,
    )
    np.testing.assert_allclose(
        plotted.sum(axis=1), matrix.sum(axis=1)[order], atol=1e-15
    )
    if np.any(np.diff(medians[order]) < 0):
        raise ValueError("Median ordering is not monotone")
    rows = []
    for rank, i in enumerate(order, 1):
        state = source["states"][i]
        rows.append(
            dict(
                rank=rank,
                source_index=int(i),
                state_id=state["state_id"],
                group=state["group"],
                median_measured_s=float(medians[i]),
                retained_frames=int(cache["counts"][i]),
                production_horizon_ps=state["production_horizon_ps"],
            )
        )
    table(WORK / "window_ordering.csv", rows)
    table(PLOTS / "relay_progress_ordered_windows_20261129.csv", rows)
    save_json(
        WORK / "ordering.json",
        dict(
            permutation=order.tolist(),
            inverse_permutation=inverse.tolist(),
            windows=rows,
            ranking="median measured projected s; exact ties canonical state_id",
        ),
    )
    labels = [
        f"{r['rank']:03d} {r['state_id']}  s={r['median_measured_s']:.3f}" for r in rows
    ]
    fig, ax = plt.subplots(figsize=(26, 24))
    im = ax.imshow(
        plotted,
        norm=LogNorm(1e-5, 1),
        cmap="viridis",
        interpolation="none",
        aspect="equal",
    )
    ax.set_xticks(np.arange(122), labels, rotation=90, fontsize=5)
    ax.set_yticks(np.arange(122), labels, fontsize=5)
    ax.set(
        xlabel="Window j ranked by median measured projected progress",
        ylabel="Window i ranked by median measured projected progress",
        title="Directed MBAR overlap — all122 histories,135200 retained frames\nBoth axes ordered by median measured projected path progress, s",
    )
    fig.colorbar(
        im,
        ax=ax,
        fraction=0.035,
        pad=0.02,
        label="Directed MBAR overlap Oij (log scale)",
    )
    fig.text(
        0.55,
        0.015,
        "Identical row/column permutation only; no symmetrization or refit.\nAll supplemental cohorts included. Connectivity does not establish PMF support or convergence.",
        ha="center",
    )
    fig.subplots_adjust(left=0.24, bottom=0.23, right=0.92, top=0.95)
    for ext in ["png", "pdf"]:
        fig.savefig(PLOTS / f"relay_progress_ordered_overlap_20261129.{ext}", dpi=180)
    plt.close(fig)
    parity = cache_parity(point, source, matrix, POOL)
    for path, expected in protected.items():
        if digest(Path(path)) != expected:
            raise ValueError("Primary frozen artifact changed")
    acceptance = dict(
        states=122,
        frames=135200,
        full_permutation=True,
        sorted_medians_monotone=True,
        directed_entries_unchanged=True,
        matrix_eigenvalues_unchanged=True,
        row_sums_unchanged=True,
        row_sum_max_error=float(abs(matrix.sum(axis=1) - 1).max()),
        cache_parity=parity,
        protected_sha256=protected,
        primary_PMF_weights_bitwise_unchanged=True,
        refits=0,
        sampling_converged=False,
    )
    save_json(WORK / "matrix_acceptance.json", acceptance)
    save_json(PLOTS / "relay_progress_ordered_overlap_20261129.json", acceptance)
    logging.info("Published full122 directed overlap in measured median order")


if __name__ == "__main__":
    logging.basicConfig(level=logging.INFO)
    main()
