"""Resolve early activation support from unchanged accepted MBAR weights."""

from __future__ import annotations

import json
import logging
import platform
import sys
from datetime import datetime, timezone
from pathlib import Path

import numpy as np
import scipy
from scipy.spatial import cKDTree

from physical_details import conditional_details
from support_math import (
    committed_transitions,
    connection,
    grid,
    histogram1d,
    profile,
    sha,
    support,
    transitions,
)

HERE = Path(__file__).resolve().parent
ANALYSIS = HERE.parents[1]
FROZEN = ANALYSIS / "latest_refresh_20261129_1800"
PROJECTION = FROZEN / "reactive_support/source/projection_fixed.py"
sys.path.insert(0, str(PROJECTION.parent))
from projection_fixed import uniform_nodes  # noqa: E402


def main() -> None:
    """Preserve all frames and render source-bound conditional diagnostics."""
    inputs = [FROZEN / "reactive_support/frames.npz", FROZEN / "sources.json"]
    data = dict(np.load(inputs[0]))
    meta = json.loads(inputs[1].read_text())
    states = meta["states"]
    q, w, s = (data[k] for k in ("q", "weights", "s"))
    assert len(w) == 143200 and len(states) == 146
    np.testing.assert_allclose(w.sum(), 1, atol=1e-12)
    for j, (left, right) in enumerate(
        (
            ("r_c_n", "r_c_og1"),
            ("r_og1_hg1", "r_nalpha_hg1"),
            ("r_nalpha_hg1", "r_nleave_hg1"),
        )
    ):
        np.testing.assert_allclose(data[left] - data[right], q[:, j], atol=1e-6)
    nodes, length = uniform_nodes(np.array(meta["config"]["path_3cv_A"]), 153)
    distance = cKDTree(nodes).query(q, workers=1)[0]
    all_frames = np.ones(len(w), dtype=bool)
    physical = (q[:, 0] < -0.8) & (q[:, 2] < -1)
    domains = {
        "all": all_frames,
        "early_s_0.20_0.40": (s >= 0.20) & (s < 0.40),
        "physical_pre_delivery": physical,
        "intact_amide_distant_attack": physical
        & (data["r_c_n"] < 1.6)
        & (data["r_c_og1"] > 2.5),
        "acyl_-1.75_-1.25_del_below_-1": (q[:, 0] >= -1.75)
        & (q[:, 0] < -1.25)
        & (q[:, 2] < -1),
        "acyl_-2.25_-1.75_del_below_-1": (q[:, 0] >= -2.25)
        & (q[:, 0] < -1.75)
        & (q[:, 2] < -1),
        "delivery_qdel_above_0": q[:, 2] > 0,
        "fixed_acyl_intact_predelivery": (q[:, 0] >= -1.75)
        & (q[:, 0] < -1.25)
        & (q[:, 2] < -1)
        & (data["r_c_n"] < 1.6),
        "strict_activation_geometry": physical
        & (data["r_c_n"] < 1.6)
        & (np.maximum(data["r_og1_hg1"], data["r_nalpha_hg1"]) < 1.5),
    }
    for threshold in (0.5, 0.75, 1.0, 1.5, 2.0):
        domains[f"physical_distance_below_{threshold}"] = physical & (
            distance < threshold
        )
    results = {
        "observed_utc": datetime.now(timezone.utc).isoformat(),
        "scope": "Fixed original common-fit weights; all 143200 observations/146 histories retained. Diagnostic conditioning and omissions only; no MBAR refit or independent-time ESS/convergence claim.",
        "coordinate_definitions": {
            "q_acyl": "C-Nleave minus C-OG1",
            "q_act": "OG1-HG1 minus Nalpha-HG1",
            "q_del": "Nalpha-HG1 minus Nleave-HG1",
            "distance": "Euclidean distance in equal unscaled Angstrom CVs to nearest of frozen 153 uniform-arclength nodes; not BGP z",
        },
        "temperature_K": 300,
        "free_energy_measure": "-kBT ln rectangular histogram density in dq_acyl dq_act (Angstrom^-2), separately minimum-shifted per grid; q_del marginalized over stated domains. No radial Jacobian or other coordinate conversion applied.",
        "owner_definition": "Nearest of native heavy atoms OG1=13916, Nalpha=13905, Nleave=19929 to HG1=13917; geometric ownership, not bond order.",
        "domains": {},
        "binwidth_sensitivity": {},
        "leave_group_out_fixed_weights": {},
    }
    edges = np.arange(0.2, 0.400001, 0.005)
    for name, mask in domains.items():
        results["domains"][name] = {
            "total": support(mask, data, states),
            "shared_proton": {
                str(width): support(mask & (abs(q[:, 1]) < width), data, states)
                for width in (0.2, 0.1, 0.05, 0.025)
            },
            "ownership_profile": profile(data, mask, edges),
        }
    for width in (0.0025, 0.005, 0.01, 0.025, 0.05):
        results["binwidth_sensitivity"][str(width)] = profile(
            data, all_frames, np.arange(0.2, 0.400001, width)
        )
    for group in sorted({st["group"] for st in states}):
        keep = np.array([st["group"] != group for st in states])[data["history"]]
        results["leave_group_out_fixed_weights"][group] = {
            "removed_mass": float(w[~keep].sum()),
            "shared_early": support(
                keep & physical & (abs(q[:, 1]) < 0.1), data, states
            ),
            "ownership_profile": profile(data, keep, edges),
        }
    results["activation_qact_profiles"] = {}
    for name in (
        "physical_pre_delivery",
        "fixed_acyl_intact_predelivery",
        "acyl_-1.75_-1.25_del_below_-1",
        "acyl_-2.25_-1.75_del_below_-1",
    ):
        mask = domains[name]
        ae = np.arange(-1.45, 1.55001, 0.05)
        counts = histogram1d(q[mask, 1], ae)
        mass = histogram1d(q[mask, 1], ae, w[mask])
        square = histogram1d(q[mask, 1], ae, w[mask] ** 2)
        density = mass / np.diff(ae)
        results["activation_qact_profiles"][name] = {
            "edges_A": ae.tolist(),
            "counts": counts.tolist(),
            "mass": mass.tolist(),
            "weight_ess": np.divide(
                mass**2, square, out=np.zeros_like(mass), where=square > 0
            ).tolist(),
            "relative_F_kcal_mol": [
                float(-0.00198720425864083 * 300 * np.log(x / density.max()))
                if x > 0
                else None
                for x in density
            ],
        }
    results["committed_activation_transitions"] = [
        committed_transitions(data, states, bond, dwell)
        for bond in (1.2, 1.25, 1.3)
        for dwell in (0.1, 0.2)
    ]
    results["native_chronology"] = transitions(data, states)
    pairs = np.array(results["native_chronology"]["pairs"])
    activation = physical[pairs[:, 0]] & physical[pairs[:, 1]]
    results["native_chronology"]["activation_owner_flips"] = int(activation.sum())
    results["native_chronology"]["activation_s_range"] = [
        float(s[pairs[activation]].min()),
        float(s[pairs[activation]].max()),
    ]
    results["native_chronology"]["total_owner_flips"] = len(pairs)
    del results["native_chronology"]["pairs"]
    np.savez_compressed(
        HERE / "transition_frame_pairs.npz", pairs=pairs, activation=activation
    )
    arrays = {"reference_nodes": nodes, "path_length_A": np.array(length)}
    results["physical_grid_connectivity"] = {}
    for width in (0.05, 0.1, 0.2):
        xe, ye = np.arange(-2.95, -0.74999, width), np.arange(-1.45, 1.55001, width)
        for name, mask in (
            ("predelivery", q[:, 2] < -1),
            ("early_s", (s >= 0.2) & (s < 0.4)),
        ):
            arrays[f"{name}_{width}_xe"], arrays[f"{name}_{width}_ye"] = xe, ye
            g = grid(q[mask, 0], q[mask, 1], w[mask], (xe, ye))
            for key, value in g.items():
                arrays[f"{name}_{width}_{key}"] = value
            results["physical_grid_connectivity"][f"{name}_{width}"] = connection(
                g["counts"], g["ess"], ye
            )
    se, de, ae = (
        np.linspace(0.2, 0.4, 81),
        np.linspace(0, 3.5, 71),
        np.linspace(-1.5, 1.6, 63),
    )
    for name, y, ye in (("s_act", q[:, 1], ae), ("s_distance", distance, de)):
        arrays[f"{name}_xe"], arrays[f"{name}_ye"] = se, ye
        g = grid(s, y, w, (se, ye))
        for key, value in g.items():
            arrays[f"{name}_{key}"] = value
        na = grid(
            s[data["hg1_owner"] == 13905],
            y[data["hg1_owner"] == 13905],
            w[data["hg1_owner"] == 13905],
            (se, ye),
        )["mass"]
        arrays[f"{name}_Nalpha_fraction"] = np.divide(
            na, g["mass"], out=np.full_like(na, np.nan), where=g["mass"] > 0
        )
    # Common physical intervals expose dependence without fitting new coordinates.
    results["joint_shared_proton_strata"] = []
    for al, ah in (
        (-2.95, -2.25),
        (-2.25, -1.75),
        (-1.75, -1.25),
        (-1.25, -0.75),
        (-0.75, 0),
        (0, 2.2),
    ):
        for dl, dh in ((-4, -2.5), (-2.5, -2), (-2, -1), (-1, 0), (0, 2.2)):
            mask = (
                (q[:, 0] >= al)
                & (q[:, 0] < ah)
                & (q[:, 2] >= dl)
                & (q[:, 2] < dh)
                & (abs(q[:, 1]) < 0.1)
            )
            results["joint_shared_proton_strata"].append(
                {
                    "acyl_interval_A": [al, ah],
                    "delivery_interval_A": [dl, dh],
                    "support": support(mask, data, states),
                }
            )
    results["fixed_acyl_intact_details"] = conditional_details(data, states)
    results["original_abrupt_bins"] = [
        {"s_interval": [lo, hi], "support": support((s >= lo) & (s < hi), data, states)}
        for lo, hi in ((0.25, 0.275), (0.275, 0.3), (0.3, 0.325), (0.325, 0.35))
    ]
    np.savez_compressed(HERE / "joint_support.npz", **arrays)
    (HERE / "results.json").write_text(
        json.dumps(results, indent=2, allow_nan=False) + "\n"
    )
    manifest = {
        "inputs": {str(path): sha(path) for path in inputs},
        "source_hashes": {
            str(path): sha(path) for path in [PROJECTION, *HERE.glob("*.py")]
        },
        "runtime": {
            "python": platform.python_version(),
            "numpy": np.__version__,
            "scipy": scipy.__version__,
        },
        "command": sys.argv,
        "input_frame_count": len(w),
        "original_weight_sum": float(w.sum()),
    }
    (HERE / "manifest.json").write_text(json.dumps(manifest, indent=2) + "\n")
    logging.info("Saved physical-support evidence for %d unchanged frames", len(w))


if __name__ == "__main__":
    logging.basicConfig(level=logging.INFO)
    main()
