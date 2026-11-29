"""All 122 native-distance distributions on the exact frozen progress bins."""

from __future__ import annotations

import csv
import logging
from collections import defaultdict
from pathlib import Path

import matplotlib.pyplot as plt
import numpy as np
from matrix import WORK, save_json, table, PLOTS
from panels import save
from qualified_distances import summarize
from nyl12_covalent.reaction_distance_stats import (
    DISTANCES,
    LABELS,
    extract_row,
    sha256,
)


def load(source: dict, cache: dict) -> dict[str, np.ndarray]:
    """Verify native rows, select one5ps discard and match every frozen CV value."""
    proofs = defaultdict(list)
    for proof in source["proofs"]:
        proofs[proof["state_id"]].append(proof)
    columns = (
        *DISTANCES,
        "q_acyl_A",
        "q_act_A",
        "q_del_A",
        "hg1_owner",
        "nalpha_h1_owner",
        "nalpha_h2_owner",
    )
    values = {key: [] for key in columns}
    hashes = {}
    for index, state in enumerate(source["states"]):
        native = []
        for proof in proofs[state["state_id"]]:
            filename = next(
                p for p in proof["source_sha256"] if p.endswith("/raw_features.csv")
            )
            path = Path(filename)
            hashes[filename] = sha256(path)
            if hashes[filename] != proof["source_sha256"][filename]:
                raise ValueError("Native CSV hash changed")
            with path.open() as stream:
                for raw in csv.DictReader(stream):
                    row = extract_row(raw)
                    row.update(
                        {
                            key: float(raw[key])
                            for key in ("q_acyl_A", "q_act_A", "q_del_A")
                        }
                    )
                    native.append(row)
        times = np.array([r["time_ps"] for r in native])
        if not np.allclose(np.diff(times), 0.05, atol=1e-4, rtol=0):
            raise ValueError("Native chronology is not contiguous")
        selected = state["window_statistics"]["selected_indices"]
        if selected != list(range(100, len(native))):
            raise ValueError("Selection differs from once-only5ps discard")
        rows = [native[i] for i in selected]
        if len(rows) != cache["counts"][index]:
            raise ValueError("Retained count differs from frozen pool")
        for key in columns:
            values[key].extend(row[key] for row in rows)
        logging.info("Validated all-distance CSVs for %s", state["state_id"])
    data = {key: np.asarray(v) for key, v in values.items()}
    q = np.column_stack([data[key] for key in ("q_acyl_A", "q_act_A", "q_del_A")])
    np.testing.assert_array_equal(q, cache["q"])
    save_json(WORK / "distance_source_hashes.json", hashes)
    np.savez_compressed(WORK / "distance_arrays.npz", **data)
    return data


def render(source: dict, cache: dict, s: np.ndarray) -> None:
    """Publish weighted empirical10–90% distance/CV populations, never a CI."""
    data = load(source, cache)
    edges = np.asarray(source["config"]["s_bin_edges"])
    centers = (edges[:-1] + edges[1:]) / 2
    bins = np.searchsorted(edges, s, side="right") - 1
    keys = [*DISTANCES, "q_acyl_A", "q_act_A", "q_del_A"]
    labels = [*LABELS, "q_acyl", "q_act", "q_del"]
    rows = []
    for group, indices in [
        ("reaction_distances", range(5)),
        ("CV_distributions", range(5, 8)),
    ]:
        fig, axes = plt.subplots(
            len(indices),
            1,
            figsize=(12, 3 * len(indices)),
            sharex=True,
            constrained_layout=True,
        )
        for ax, k in zip(np.atleast_1d(axes), indices, strict=True):
            statistics = []
            for b, center in enumerate(centers):
                mask = bins == b
                if not mask.any():
                    continue
                weights = np.exp(
                    cache["logweights"][mask] - cache["logweights"][mask].max()
                )
                weighted = summarize(data[keys[k]][mask], weights)
                raw = summarize(data[keys[k]][mask], np.ones(mask.sum()))
                rows.append(
                    dict(
                        s=float(center),
                        observable=keys[k],
                        raw_frames=int(mask.sum()),
                        **{
                            f"weighted_{name}": value
                            for name, value in weighted.items()
                        },
                        **{f"raw_{name}": value for name, value in raw.items()},
                    )
                )
                statistics.append((center, weighted, raw))
            x = [r[0] for r in statistics]
            median = np.array([r[1]["median_A"] for r in statistics])
            low = np.array([r[1]["p10_A"] for r in statistics])
            high = np.array([r[1]["p90_A"] for r in statistics])
            ax.errorbar(
                x,
                median,
                yerr=[median - low, high - median],
                fmt="o",
                ms=3,
                lw=0.8,
                label="MBAR weighted median/10–90%",
            )
            ax.scatter(
                x,
                [r[2]["median_A"] for r in statistics],
                marker="x",
                s=12,
                label="Raw median",
            )
            ax.set_ylabel(labels[k] + " (Å)")
        axes[0].set_title(
            "All 122 histories; exact frozen progress bins\nEmpirical populations, not confidence intervals; points unconnected"
        )
        axes[0].legend()
        axes[-1].set_xlabel("Projected path progress, s")
        save(fig, group)
    table(PLOTS / "relay_progress_ordered_distance_CV_statistics_20261129.csv", rows)
    save_json(WORK / "distance_CV_statistics.json", rows)
