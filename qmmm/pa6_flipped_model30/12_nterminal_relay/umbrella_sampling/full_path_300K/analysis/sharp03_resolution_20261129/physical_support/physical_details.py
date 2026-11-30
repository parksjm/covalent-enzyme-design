"""Predeclared physical-domain thermodynamics with stable local accumulation."""

from __future__ import annotations

import numpy as np

from support_math import connection, grid, histogram1d, support

KT = 0.00198720425864083 * 300


def conditional_details(data: dict, states: list[dict]) -> dict:
    """Describe intact-amide, fixed-acyl activation without a new estimator fit."""
    q, w = data["q"], data["weights"]
    domain = (
        (q[:, 0] >= -1.75) & (q[:, 0] < -1.25) & (q[:, 2] < -1) & (data["r_c_n"] < 1.6)
    )
    oh, nh = data["r_og1_hg1"], data["r_nalpha_hg1"]
    result = {
        "definition": "-1.75<=qacyl<-1.25 A; qdel<-1 A; C-Nleave<1.6 A. ALL qualifying frames, no state-selected refit.",
        "domain_support": support(domain, data, states),
        "shared_bridge": support(
            domain & (abs(q[:, 1]) < 0.1) & (np.maximum(oh, nh) < 1.5), data, states
        ),
        "profiles": {},
        "basin_probabilities": {},
        "narrow_delivery_support": [],
    }
    total = w[domain].sum()
    for width in (0.05, 0.1):
        edges = np.arange(-1.5, 1.50001, width)
        counts = histogram1d(q[domain, 1], edges)
        mass = histogram1d(q[domain, 1], edges, w[domain])
        square = histogram1d(q[domain, 1], edges, w[domain] ** 2)
        density = mass / np.diff(edges) / total
        result["profiles"][str(width)] = {
            "edges_A": edges.tolist(),
            "count": counts.tolist(),
            "conditional_mass": (mass / total).tolist(),
            "weight_ess": np.divide(
                mass**2, square, out=np.zeros_like(mass), where=square > 0
            ).tolist(),
            "relative_F_kcal_mol": [
                float(-KT * np.log(d / density.max())) if d > 0 else None
                for d in density
            ],
        }
    for label, donor, acceptor in (
        (
            "nearest_native_owner",
            data["hg1_owner"] == 13916,
            data["hg1_owner"] == 13905,
        ),
        ("committed_geometry_1.3A", (oh < 1.3) & (nh > 1.5), (nh < 1.3) & (oh > 1.5)),
        ("qact_below_-0.5_above_0.5", q[:, 1] < -0.5, q[:, 1] > 0.5),
    ):
        d, a = w[domain & donor].sum(), w[domain & acceptor].sum()
        result["basin_probabilities"][label] = {
            "OH_conditional_probability": float(d / total),
            "NalphaH_conditional_probability": float(a / total),
            "deltaG_NalphaH_minus_OH_kcal_mol": float(-KT * np.log(a / d)),
            "OH_support": support(domain & donor, data, states),
            "Nalpha_support": support(domain & acceptor, data, states),
        }
    for lo, hi in ((-3.0, -2.5), (-2.5, -2), (-2, -1.5), (-1.5, -1.0)):
        mask = (q[:, 2] >= lo) & (q[:, 2] < hi) & (data["r_c_n"] < 1.6)
        xe, ye = np.arange(-2.95, -0.74999, 0.1), np.arange(-1.45, 1.55001, 0.1)
        g = grid(q[mask, 0], q[mask, 1], w[mask], (xe, ye))
        bridge = domain & mask & (abs(q[:, 1]) < 0.1) & (np.maximum(oh, nh) < 1.5)
        result["narrow_delivery_support"].append(
            {
                "qdel_interval_A": [lo, hi],
                "fixed_acyl_shared_bridge": support(bridge, data, states),
                "whole_acyl_grid_connectivity": connection(g["counts"], g["ess"], ye),
            }
        )
    return result
