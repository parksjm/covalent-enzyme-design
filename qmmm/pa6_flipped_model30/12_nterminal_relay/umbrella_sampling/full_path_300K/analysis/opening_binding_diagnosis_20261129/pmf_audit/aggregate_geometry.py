"""Aggregate native geometry using the unchanged full first-BGP-cell weights."""

from __future__ import annotations

import csv
from datetime import datetime, timezone
from pathlib import Path

import numpy as np

from audit import describe, digest, write_json

HERE = Path(__file__).resolve().parent


def main() -> None:
    """Report covered mass and honest missing-mass bounds for diagnostic probes."""
    source = HERE.parent / "movie_audit/firstcell_native_metrics_attempt02.csv"
    rows = list(csv.DictReader(source.open()))
    mapping = {
        int(row["pool_row"]): row
        for row in csv.DictReader((HERE / "first_bgp_bin_native_map.csv").open())
    }
    ids = np.array([int(row["pool_row"]) for row in rows])
    assert len(ids) == len(set(ids))
    weights = np.array([float(mapping[i]["firstbin_weight_fraction"]) for i in ids])
    np.testing.assert_allclose(
        weights, [float(row["firstbin_weight_fraction"]) for row in rows], atol=1e-15
    )
    names = (
        "og1_c_A",
        "oxygen_phe_n_A",
        "oxygen_asn_nd2_A",
        "bd_deg",
        "phi_deg",
        "hg1_og1_A",
        "hg1_thr_n_A",
    )
    a = {name: np.array([float(row[name]) for row in rows]) for name in names}
    assert all(np.isfinite(values).all() for values in a.values())
    covered = float(weights.sum())
    probes = {"positive_phi": a["phi_deg"] > 0}
    for threshold in (3.0, 3.5, 4.0, 5.0):
        probes[f"both_oxyanion_distances_below_{threshold:g}_A"] = (
            a["oxygen_phe_n_A"] < threshold
        ) & (a["oxygen_asn_nd2_A"] < threshold)
    probes["both_oxyanion_distances_above_4_A"] = (a["oxygen_phe_n_A"] > 4) & (
        a["oxygen_asn_nd2_A"] > 4
    )
    probes["negative_phi"] = a["phi_deg"] < 0
    probes["BD_90_to_130_degrees"] = (a["bd_deg"] >= 90) & (a["bd_deg"] <= 130)
    result = {
        "observed_utc": datetime.now(timezone.utc).isoformat(),
        "source": str(source),
        "source_sha256": digest(source),
        "measured_rows": len(rows),
        "full_firstcell_rows": len(mapping),
        "measured_conditional_mass": covered,
        "unresolved_conditional_mass": max(0.0, 1 - covered),
        "weighted_summaries_conditioned_on_measured_subset": {
            name: describe(values, weights) for name, values in a.items()
        },
        "diagnostic_probes_not_acceptance_gates": {
            name: {
                "measured_mass_on_full_firstcell_denominator": float(
                    weights[mask].sum()
                ),
                "possible_full_fraction_min": float(weights[mask].sum()),
                "possible_full_fraction_max": float(weights[mask].sum() + 1 - covered),
            }
            for name, mask in probes.items()
        },
        "interpretation": "Fractions preserve all source weights; geometric probes are descriptive, not state filters or new scientific acceptance gates. No extrapolation over missing mass.",
    }
    write_json("firstcell_geometry_weighted_complete.json", result)


if __name__ == "__main__":
    main()
