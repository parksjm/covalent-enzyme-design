"""Oxygen-only steric diagnostic; never create or move a physical water."""

from __future__ import annotations

from collections import Counter
import json
from pathlib import Path

import numpy as np


def cone_points(carbon: np.ndarray, oxygen: np.ndarray) -> np.ndarray:
    """Sample a 2.8–3.5 Å attack cone at 95–125° around a carbonyl."""
    axis = np.asarray(oxygen - carbon, dtype=float)
    axis /= np.linalg.norm(axis)
    helper = np.eye(3)[np.argmin(np.abs(axis))]
    first = np.cross(axis, helper)
    first /= np.linalg.norm(first)
    second = np.cross(axis, first)
    return np.array(
        [
            carbon
            + radius
            * (
                np.cos(theta) * axis
                + np.sin(theta) * (np.cos(phi) * first + np.sin(phi) * second)
            )
            for radius in np.linspace(2.8, 3.5, 8)
            for theta in np.deg2rad(np.arange(95, 126, 5))
            for phi in np.deg2rad(np.arange(0, 360, 5))
        ]
    )


def _angle(a: np.ndarray, b: np.ndarray, c: np.ndarray) -> float:
    u, v = a - b, c - b
    return float(
        np.degrees(
            np.arccos(
                np.clip(np.dot(u, v) / (np.linalg.norm(u) * np.linalg.norm(v)), -1, 1)
            )
        )
    )


def screen(data: dict) -> dict:
    """Compare oxygen sites with native Amber Rmin/2 sums at three tolerances."""
    site = {
        k: np.asarray(v) if v is not None else None for k, v in data["site"].items()
    }
    points = cone_points(site["19916"], site["19917"])
    # The attacked carbon is excluded from a nonreactive hard-sphere screen.
    atoms = [
        dict(a, category="acyl_chain")
        if a.get("residue") == "P6I" and a["category"] == "protein"
        else a
        for a in data["atoms_within8A"]
        if a["parent_atom"] != 19916
    ]
    xyz = np.array([a["xyz_A"] for a in atoms])
    distances = np.linalg.norm(points[:, None, :] - xyz[None, :, :], axis=2)
    sums = np.array([a["rmin_A"] + data["water_oxygen_rmin_A"] for a in atoms])
    results = {}
    for scale in (0.75, 0.8, 0.85):
        shortfall = scale * sums[None, :] - distances
        solute = np.array([a["category"] != "water" for a in atoms])
        for label, mask in (
            ("all_heavy", np.ones(len(atoms), dtype=bool)),
            ("solute_heavy", solute),
        ):
            selected = np.flatnonzero(mask)
            maximum = shortfall[:, mask].max(axis=1)
            best = int(np.argmin(maximum))
            blockers = selected[np.argmax(shortfall[:, mask], axis=1)]
            counts = Counter(int(i) for i in blockers[maximum > 0])
            results[f"{label}_scale{scale}"] = {
                "clear_sites": int(np.sum(maximum <= 0)),
                "sampled_sites": len(points),
                "least_blocked_site_xyz_A": points[best].tolist(),
                "least_blocked_maximum_shortfall_A": float(maximum[best]),
                "top_dominant_blockers": [
                    dict(atoms[k], blocked_sites=v) for k, v in counts.most_common(8)
                ],
                "least_blocked_site_contacts": [
                    dict(
                        atoms[k],
                        distance_A=float(distances[best, k]),
                        threshold_A=float(scale * sums[k]),
                        shortfall_A=float(shortfall[best, k]),
                    )
                    for k in selected[np.argsort(shortfall[best, mask])[-5:][::-1]]
                ],
            }
    na, og, carbon, oxygen = (site[k] for k in ("13905", "13916", "19916", "19917"))
    vectors = (og - na, carbon - og, oxygen - carbon)
    n1, n2 = np.cross(vectors[0], vectors[1]), np.cross(vectors[1], vectors[2])
    torsion = float(
        np.degrees(
            np.arctan2(
                np.dot(np.cross(n1, n2), vectors[1] / np.linalg.norm(vectors[1])),
                np.dot(n1, n2),
            )
        )
    )
    return {
        "screen": results,
        "Nalpha_C_A": float(np.linalg.norm(na - carbon)),
        "Nalpha_C_Ocarbonyl_deg": _angle(na, carbon, oxygen),
        "Nalpha_OG1_C_Ocarbonyl_torsion_deg": torsion,
    }


def main() -> None:
    """Write the separate endpoint-only cone diagnostic."""
    root = Path(__file__).resolve().parent
    source = json.loads((root / "cone_endpoint_inputs_retry01.json").read_text())
    result = {
        "observation_utc": source["observed_utc"],
        "stage": source["stage"],
        "method": "4032 O-only positions: r2.8:0.1:3.5A, theta95:5:125deg, azimuth0:5:355deg; heavy atom clearance = distance - scale*(Amber atom Rmin/2 + TIP3P O Rmin/2); Cacyl excluded; all remaining atoms within8A included, no missing possible blocker (max sum below4A).",
        "limitations": [
            "Geometric endpoint diagnostic, no energy, probability or free-energy inference.",
            "Oxygen sites only; water hydrogen orientation and connected entry paths are not tested.",
            "Solute-only clearance does not imply a hydrated attack state.",
            "Counts of dominant blockers count grid sites, not independent samples.",
        ],
        "replicas": {b: screen(d) for b, d in source["replicas"].items()},
    }
    (root / "attack_cone.json").write_text(json.dumps(result, indent=2) + "\n")
    lines = [
        "# Endpoint attack-cone diagnostic",
        "",
        "Accepted production01 endpoints (5 ps production each). This oxygen-only geometric screen samples 4,032 positions per replica: O–C 2.8–3.5 Å, O–C–O 95–125°, every 5° in azimuth. A clash means d < s × (native Amber Rmin/2 sum); the attacked C is excluded. No atom or water is moved. All possible blockers are included by the 8 Å extraction radius; P6I acyl atoms are classified by residue identity, correcting the extraction's narrower numeric range.",
        "",
        "| Replica | Clear sites s=.75/.80/.85 | Nα–C Å | Nα–C–O ° | Nα–OG1–C–O torsion ° |",
        "|---|---:|---:|---:|---:|",
    ]
    for branch, data in result["replicas"].items():
        counts = "/".join(
            str(data["screen"][f"all_heavy_scale{s}"]["clear_sites"])
            for s in (0.75, 0.8, 0.85)
        )
        lines.append(
            f"| {branch} | {counts} | {data['Nalpha_C_A']:.2f} | "
            f"{data['Nalpha_C_Ocarbonyl_deg']:.1f} | "
            f"{data['Nalpha_OG1_C_Ocarbonyl_torsion_deg']:.1f} |"
        )
    lines += [
        "",
        "The removed-product endpoints have small geometrically clear sectors despite zero observed attacking waters. Retained seed01 is marginal and sensitive to the hard-sphere tolerance; retained seed02 remains blocked even at s=.75. Dominant obstructions are the acyl chain (P6I C3/C4/C5), catalytic Thr N/CG2 and Asn backbone O; the named leading blockers are movable. Product removal is not sufficient to hydrate the attack cone within the observed 5 ps. Different local conformations may contribute, so this endpoint comparison does not isolate product occlusion or establish an energetic preference.",
        "",
        "The diagnostic does not orient water hydrogens, test connected entry paths, relax atoms, measure hydration free energy or demonstrate an Nα/Asp proton relay. Continue the unchanged authorized 25 ps comparison before selecting a new chemistry or steering protocol. Exact atom IDs, native radii, contact shortfalls and sensitivity results are in attack_cone.json; source-coordinate hashes are in cone_endpoint_inputs_retry01.json.",
    ]
    (root / "ATTACK_CONE.md").write_text("\n".join(lines) + "\n")


if __name__ == "__main__":
    main()
