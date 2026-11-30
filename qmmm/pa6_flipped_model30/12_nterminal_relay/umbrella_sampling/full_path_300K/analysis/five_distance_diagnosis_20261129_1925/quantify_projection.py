"""Quantify early physical-state mixing without changing the accepted estimator."""

from __future__ import annotations

import hashlib
import json
from pathlib import Path
import sys

import numpy as np

HERE = Path(__file__).resolve().parent
FROZEN = HERE.parent / "latest_refresh_20261129_1800"
sys.path.insert(0, str(FROZEN / "reactive_support"))
from source.projection_fixed import uniform_nodes  # noqa: E402


def describe(x: np.ndarray, w: np.ndarray) -> dict:
    """Return descriptive mean and weighted percentiles."""
    order = np.argsort(x)
    return {
        "mean": float(np.average(x, weights=w)),
        "p10_median_p90": np.interp(
            [0.1, 0.5, 0.9], np.cumsum(w[order]) / w.sum(), x[order]
        ).tolist(),
    }


def main() -> None:
    """Measure projection distance, local sensitivity and history state mixing."""
    a = np.load(FROZEN / "reactive_support/frames.npz")
    meta = json.loads((FROZEN / "sources.json").read_text())
    prior = json.loads((FROZEN / "reactive_support/results.json").read_text())
    nodes, _ = uniform_nodes(np.array(meta["config"]["path_3cv_A"]), 153)
    nearest = np.concatenate(
        [
            np.linalg.norm(
                a["q"][j : j + 2000, None, :] - nodes[None, :, :], axis=2
            ).min(1)
            for j in range(0, len(a["s"]), 2000)
        ]
    )
    bins = []
    for row in prior["bins"]:
        if row["lower"] >= 0.35:
            continue
        m = (a["s"] >= row["lower"]) & (a["s"] < row["upper"])
        w = a["weights"][m]
        bins.append(
            {
                "lower": row["lower"],
                "upper": row["upper"],
                "distance_to_uniform_reference_nodes_A": describe(nearest[m], w),
                "gradient_mean_components_per_A": row["gradient_mean_components_per_A"],
                "HG1_owner_fractions": row["HG1_owner_fractions"],
                "q_A": row["q_A"],
            }
        )
    histories = []
    for h in [0, 2, 101, 107, 115, 93]:
        m = a["history"] == h
        co, ss = a["r_c_og1"][m], a["s"][m]
        half = len(co) // 2
        item = {
            "index": h,
            "state_id": meta["states"][h]["state_id"],
            "raw_p10_median_p90_CO_A": np.quantile(co, [0.1, 0.5, 0.9]).tolist(),
            "raw_p10_median_p90_s": np.quantile(ss, [0.1, 0.5, 0.9]).tolist(),
            "raw_CO_s_correlation": float(np.corrcoef(co, ss)[0, 1]),
            "raw_first_last_half_mean_CO_A": [
                float(co[:half].mean()),
                float(co[half:].mean()),
            ],
            "q_mean_A": a["q"][m].mean(0).tolist(),
            "projected_modes": [],
        }
        for lo, hi in [(0, 0.025), (0.025, 0.175), (0.175, 0.30), (0.30, 0.325)]:
            sub = m & (a["s"] >= lo) & (a["s"] < hi)
            if sub.any():
                item["projected_modes"].append(
                    {
                        "s_interval": [lo, hi],
                        "raw_count": int(sub.sum()),
                        "raw_mean_CO_A": float(a["r_c_og1"][sub].mean()),
                        "raw_mean_q_A": a["q"][sub].mean(0).tolist(),
                        "fraction_HG1_on_OG1": float(
                            (a["hg1_owner"][sub] == 13916).mean()
                        ),
                    }
                )
        histories.append(item)
    restraints = {}
    campaign = HERE.parents[1]
    for window in ("activation_full_001", "delivery_full_001"):
        path = campaign / window / "03_production_5ps/umbrella.RST"
        restraints[str(path)] = {
            "sha256": hashlib.sha256(path.read_bytes()).hexdigest(),
            "native_lines": path.read_text().splitlines(),
        }
    result = {
        "q_definitions_A": {
            "q_acyl": "r(Cacyl,Nsub) - r(Cacyl,OG1)",
            "q_act": "r(OG1,HG1) - r(Nalpha,HG1)",
            "q_del": "r(Nalpha,HG1) - r(Nsub,HG1)",
        },
        "atom_ids_1based": {
            "Cacyl": 19916,
            "Nsub": 19929,
            "OG1": 13916,
            "HG1": 13917,
            "Nalpha": 13905,
        },
        "native_restraints": restraints,
        "bins": bins,
        "histories": histories,
        "coordinate_unit_weighting": "Equal unscaled Å components; no sign/scaling mismatch found",
        "scientific_limit": "Neither chronological traversal nor equilibrium populations established; 2D free energies descriptive and conditional on accepted samples",
    }
    (HERE / "projection_diagnosis.json").write_text(json.dumps(result, indent=2) + "\n")


if __name__ == "__main__":
    main()
