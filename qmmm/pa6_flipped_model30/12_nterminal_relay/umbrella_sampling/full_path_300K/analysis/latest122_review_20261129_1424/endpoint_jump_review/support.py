"""Conditional physical-map support and raw chronology of the BGP early rise."""

from __future__ import annotations

import json
from pathlib import Path

import numpy as np

HERE = Path(__file__).resolve().parent


def main() -> None:
    """Save unsmoothed conditional grids and descriptive chronology summaries."""
    a = np.load(HERE / "frames.npz")
    r = json.loads((HERE / "results.json").read_text())
    sources = json.loads((HERE.parent / "sources.json").read_text())
    q, w, s, histories = [a[k] for k in ("q", "weights", "s", "history")]
    physical_edges = [
        np.arange(
            np.floor(x.min() * 10) / 10, np.ceil(x.max() * 10) / 10 + 0.10001, 0.1
        )
        for x in q.T
    ]
    arrays = {
        "acyl_edges": physical_edges[0],
        "activation_edges": physical_edges[1],
        "delivery_edges": physical_edges[2],
    }
    results = []
    for row in r["bins"]:
        if not 0.25 <= row["center"] < 0.375:
            continue
        mask = (s >= row["lower"]) & (s < row["upper"])
        local = {"s": row["center"], "physical_2D_support": {}}
        for name, axis in [("acyl_activation", 1), ("acyl_delivery", 2)]:
            edges = (physical_edges[0], physical_edges[axis])
            mass = np.histogram2d(
                q[mask, 0], q[mask, axis], bins=edges, weights=w[mask]
            )[0]
            square = np.histogram2d(
                q[mask, 0], q[mask, axis], bins=edges, weights=w[mask] ** 2
            )[0]
            ess = np.divide(mass**2, square, out=np.zeros_like(mass), where=square > 0)
            conditional = mass / mass.sum()
            local["physical_2D_support"][name] = {
                "occupied_0_1A_cells": int(np.sum(mass > 0)),
                "conditional_mass_ESS_below10": float(conditional[ess < 10].sum()),
                "maximum_cell_fraction": float(conditional.max()),
            }
            key = f"s{row['center']:.4f}_{name}"
            arrays[key + "_conditional_mass"] = conditional
            arrays[key + "_ess"] = ess
        labels = [x["state_id"] for x in row["histories"][:3]]
        chronology = []
        for label in labels:
            h = next(
                i for i, st in enumerate(sources["states"]) if st["state_id"] == label
            )
            ix = np.flatnonzero(histories == h)
            split = len(ix) // 2
            summaries = []
            for label_half, index in [
                ("early_retained_half", ix[:split]),
                ("late_retained_half", ix[split:]),
            ]:
                summaries.append(
                    {
                        "half": label_half,
                        "frames": len(index),
                        "production_time_range_ps": [
                            float(a["time_ps"][index[0]]),
                            float(a["time_ps"][index[-1]]),
                        ],
                        "raw_q_medians_A": np.median(q[index], axis=0).tolist(),
                        "raw_fraction_in_this_BGP_bin": float(mask[index].mean()),
                        "raw_HG1_Nterm_fraction": float(
                            (a["hg1_owner"][index] == 13905).mean()
                        ),
                        "raw_HG1_OG1_fraction": float(
                            (a["hg1_owner"][index] == 13916).mean()
                        ),
                    }
                )
            chronology.append(
                {
                    "state_id": label,
                    "retained_HG1_owner_changes": int(
                        np.sum(np.diff(a["hg1_owner"][ix]) != 0)
                    ),
                    "raw_halves": summaries,
                }
            )
        local["dominant_history_chronology"] = chronology
        results.append(local)
    np.savez_compressed(HERE / "conditional_physical2d_support.npz", **arrays)
    (HERE / "time_and_physical2d_support.json").write_text(
        json.dumps(
            {
                "scope": "Conditional support and raw per-history chronology; no MBAR time-split refits or independent-time ESS claim.",
                "bins": results,
            },
            indent=2,
        )
        + "\n"
    )


if __name__ == "__main__":
    main()
