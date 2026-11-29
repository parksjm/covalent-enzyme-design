"""Render the accepted cached whole-path directed MBAR overlap, without refitting."""

from __future__ import annotations

import csv
import hashlib
import json
import logging
from collections import Counter
from pathlib import Path

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
from matplotlib.colors import LogNorm
from overlap_data import cache_parity, ordering, short_label

BASE = Path(__file__).resolve().parents[2]
SOURCE = (
    BASE
    / "analysis/support_refresh_20261128_evening/latest106/checkpoint_boundary10ps_latest100"
)
OUT = BASE / "plots/relay_whole_path_overlap_20261128_evening"
GROUPS = [
    "main57",
    "old_targets4",
    "activation_grid33",
    "geranium_mixing6",
    "reactant_boundary6",
]
GROUP_LABELS = [
    "Main path (57)",
    "Targets (4)",
    "Activation grid (33)",
    "Mixing (6)",
    "Initial Geranium checks (6)",
]


def sha256(path: Path) -> str:
    """Return a file's SHA256 digest."""
    return hashlib.sha256(path.read_bytes()).hexdigest()


def main() -> None:
    """Write matrix, original-path neighbors, exact mappings and source provenance."""
    point = json.loads((SOURCE / "point.json").read_text())
    sources = json.loads((SOURCE / "sources.json").read_text())
    acceptance = json.loads((SOURCE / "acceptance.json").read_text())
    prepared = json.loads((BASE / "prepared.json").read_text())
    assert all(
        acceptance[k]
        for k in ("process_complete", "native_parity_validated", "exact_native_order")
    )
    states = sources["states"]
    overlap = np.asarray(point["overlap"])
    assert overlap.shape == (len(states), len(states))
    permutation, main_indices = ordering(states, prepared["windows"])
    parity = cache_parity(point, sources, overlap, SOURCE)
    plotted = overlap[np.ix_(permutation, permutation)]
    np.testing.assert_array_equal(
        plotted[np.ix_(np.argsort(permutation), np.argsort(permutation))], overlap
    )
    rows = []
    for position, (i, j) in enumerate(zip(main_indices[:-1], main_indices[1:]), 1):
        rows.append(
            {
                "path_pair_index": position,
                "from_state_id": states[i]["state_id"],
                "to_state_id": states[j]["state_id"],
                "from_matrix_source_index": i,
                "to_matrix_source_index": j,
                "forward_Oij": float(overlap[i, j]),
                "reverse_Oji": float(overlap[j, i]),
                "minimum_bidirectional": float(min(overlap[i, j], overlap[j, i])),
            }
        )
    with OUT.with_name(OUT.name + "_neighbors.csv").open("w") as handle:
        writer = csv.DictWriter(handle, fieldnames=list(rows[0]))
        writer.writeheader()
        writer.writerows(rows)
    plt.rcParams.update(
        {
            "font.family": "DejaVu Sans",
            "font.size": 14,
            "axes.titlesize": 22,
            "axes.labelsize": 18,
            "savefig.facecolor": "white",
        }
    )
    fig, ax = plt.subplots(figsize=(20, 18))
    im = ax.imshow(
        plotted,
        norm=LogNorm(1e-5, 1),
        cmap="viridis",
        interpolation="none",
        aspect="equal",
    )
    labels = [
        f"{k + 1:03d} {short_label(states[i])}" for k, i in enumerate(permutation)
    ]
    ax.set_xticks(range(len(states)), labels, rotation=90, fontsize=6.5)
    ax.set_yticks(range(len(states)), labels, fontsize=6.5)
    ax.set_xlabel("Biased ensemble j (display index + label)")
    ax.set_ylabel("Biased ensemble i (display index + label)")
    cursor = 0
    for group, label in zip(GROUPS, GROUP_LABELS):
        n = sum(s["group"] == group for s in states)
        if cursor:
            ax.axhline(cursor - 0.5, color="white", lw=1.2)
            ax.axvline(cursor - 0.5, color="white", lw=1.2)
        ax.text(
            cursor + (n - 1) / 2,
            -3.8,
            label,
            ha="center",
            va="bottom",
            fontsize=10,
            rotation=0 if n > 10 else 65,
        )
        cursor += n
    cb = fig.colorbar(im, ax=ax, fraction=0.034, pad=0.025, extend="min")
    cb.set_label(r"MBAR overlap $O_{ij}$ (log scale)")
    ax.set_title(
        "MBAR overlap across the reaction pathway\n57 original + 49 supplemental states",
        pad=95,
    )
    fig.text(
        0.5,
        0.028,
        "106 accepted histories · 98,000 retained frames · main 80 ps; initial Geranium checks 10 ps\nPrescribed 5 ps production discard per history; no row renormalization or symmetrization.\n16 newly launched histories excluded. Good biased-state overlap does not establish unbiased-bin support or convergence.",
        ha="center",
        fontsize=13,
    )
    fig.subplots_adjust(left=0.12, right=0.91, top=0.86, bottom=0.16)
    for suffix in (".png", ".pdf"):
        fig.savefig(OUT.with_suffix(suffix), dpi=220)
    plt.close(fig)
    fig, ax = plt.subplots(figsize=(18, 8))
    x = np.arange(1, 57)
    ax.scatter(
        x,
        [r["forward_Oij"] for r in rows],
        marker="^",
        color="#0072B2",
        label=r"Forward $O_{i,i+1}$",
        s=38,
    )
    ax.scatter(
        x,
        [r["reverse_Oji"] for r in rows],
        marker="v",
        color="#D55E00",
        label=r"Reverse $O_{i+1,i}$",
        s=38,
    )
    ax.set_ylim(0, 0.32)
    boundary = (
        next(
            i for i, w in enumerate(prepared["windows"], 1) if w["chart"] == "delivery"
        )
        - 1
    )
    ax.axvline(boundary, color="#009E73", lw=1, ls=":")
    ax.annotate(
        f"Chart join: A031 ↔ D001 (pair {boundary})",
        (
            boundary,
            min(rows[boundary - 1]["forward_Oij"], rows[boundary - 1]["reverse_Oji"]),
        ),
        xytext=(boundary + 3, 0.06),
        arrowprops={"arrowstyle": "->", "color": "#009E73"},
        fontsize=12,
    )
    ax.set_xticks([1, 5, 10, 15, 20, 25, 31, 35, 40, 45, 50, 56])
    ax.set_xlabel("Adjacent pair along the original reaction path")
    ax.set_ylabel("Directed MBAR overlap")
    ax.set_title("MBAR overlap between adjacent umbrella windows")
    ax.legend(loc="lower left", fontsize=12)
    ax.grid(axis="y", alpha=0.15)
    fig.text(
        0.5,
        0.025,
        "106 histories · 98,000 frames · original path 80 ps · 16 newly launched histories excluded. Exact pairs in CSV.\nBiased-state overlap does not establish equilibrium or precise unbiased PMF bins.",
        ha="center",
        fontsize=12,
    )
    fig.subplots_adjust(bottom=0.19, top=0.9, left=0.08, right=0.98)
    for suffix in (".png", ".pdf"):
        fig.savefig(OUT.with_name(OUT.name + "_neighbors").with_suffix(suffix), dpi=220)
    plt.close(fig)
    adjacency = np.minimum(overlap, overlap.T) >= 0.001
    reached = {0}
    while True:
        expanded = reached | set(np.where(adjacency[list(reached)].any(axis=0))[0])
        if expanded == reached:
            break
        reached = expanded
    metadata = {
        "source": str(SOURCE),
        "source_sha256": {
            str(p): sha256(p)
            for p in [
                SOURCE / n
                for n in (
                    "point.json",
                    "sources.json",
                    "acceptance.json",
                    "weights.npz",
                )
            ]
            + [
                BASE / "prepared.json",
                Path(__file__),
                Path(__file__).with_name("overlap_data.py"),
            ]
        },
        "states": len(states),
        "frames": point["frames"],
        "source_acceptance": acceptance,
        "state_mapping": [
            {
                "display_index_1based": k + 1,
                "source_index_0based": i,
                "state_id": states[i]["state_id"],
                "group": states[i]["group"],
            }
            for k, i in enumerate(permutation)
        ],
        "source_horizons": [
            {"group": g, "production_ps": h, "discard_once_ps": d, "histories": n}
            for (g, h, d), n in Counter(
                (s["group"], s["production_horizon_ps"], s["discard_once_ps"])
                for s in states
            ).items()
        ],
        "cache_parity": parity,
        "row_sum_max_error": float(np.max(np.abs(overlap.sum(axis=1) - 1))),
        "graph": {
            "edge_definition": "min(Oij,Oji)>=0.001",
            "connected": len(reached) == len(states),
            "interpretation": "connectivity diagnostic only",
        },
        "worst_primary_adjacencies": sorted(
            rows, key=lambda r: r["minimum_bidirectional"]
        )[:10],
        "newly_launched_16_included": False,
        "sampling_converged": False,
        "primary_PMF_replacement": False,
        "matrix_operation": "identical row/column permutation only; plotted values below 1e-5 use under-range color; original values preserved in source",
        "limitations": "Biased-state overlap does not establish unbiased-bin precision, equilibrium, chemical acceptance or a validated barrier.",
    }
    OUT.with_suffix(".json").write_text(json.dumps(metadata, indent=2) + "\n")
    (Path(__file__).parent / "metadata.json").write_text(
        json.dumps(metadata, indent=2) + "\n"
    )
    logging.info(
        "Published %s; cache max error %.3g",
        OUT,
        parity["maximum_absolute_overlap_error"],
    )


if __name__ == "__main__":
    logging.basicConfig(level=logging.INFO)
    main()
