"""Stream a fixed accepted hydration subset and rank joint attack/base contacts."""

from __future__ import annotations

import csv
import hashlib
import json
import logging
from pathlib import Path
from typing import Any

import numpy as np
from scipy.io import netcdf_file

from nyl12_covalent.deacylation_water_geometry import (
    _hbond,
    _topology,
    angle,
    image_near,
)

ROOT = Path(__file__).resolve().parents[3]
OUT = Path(__file__).resolve().parent
AUDIT = ROOT / "analysis/low_interaction_readiness_20261129/deacylation/audit.json"
BASES = {"Nalpha": [13905], "Asp272": [14559, 14560], "Asp274": [14578, 14579]}
LOGGER = logging.getLogger(__name__)


def digest(path: Path) -> str:
    """Return a streaming SHA256 digest."""
    result = hashlib.sha256()
    with path.open("rb") as stream:
        for block in iter(lambda: stream.read(1024 * 1024), b""):
            result.update(block)
    return result.hexdigest()


def measure(
    xyz: np.ndarray, box: np.ndarray, waters: list[dict[str, Any]]
) -> list[dict[str, Any]]:
    """Measure every water within six angstrom of the native acyl carbon."""
    carbon = xyz[19915]
    carbonyl = image_near(xyz[[19916]], carbon, box)[0]
    oxygens = image_near(xyz[[w["o"] for w in waters]], carbon, box)
    distances = np.linalg.norm(oxygens - carbon, axis=1)
    rows = []
    for wi in np.flatnonzero(distances <= 6):
        water = waters[int(wi)]
        oxygen = oxygens[wi]
        attack = float(angle(oxygen, carbon, carbonyl))
        cog = float(np.linalg.norm(image_near(xyz[[13915]], carbon, box)[0] - carbon))
        cnl = float(np.linalg.norm(image_near(xyz[[19928]], carbon, box)[0] - carbon))
        product = float(
            np.linalg.norm(image_near(xyz[[19928]], oxygen, box)[0] - oxygen)
        )
        for base, atom_ids in BASES.items():
            ha, da, dha, aid = _hbond(
                oxygen, xyz[water["h"]], xyz[np.array(atom_ids) - 1], atom_ids, box
            )
            agate = 85 <= attack <= 135
            hgate = ha <= 2.8 and dha >= 120
            dgate = da <= 3.6
            # Rank by explicit geometric gate count, then continuous violations.
            penalty = (
                max(0.0, distances[wi] - 3.5)
                + max(0.0, 85 - attack, attack - 135) / 30
                + max(0.0, ha - 2.8)
                + max(0.0, 120 - dha) / 30
                + max(0.0, da - 3.6)
            )
            row = {
                "water_residue": water["residue"],
                "water_O_1based": water["o"] + 1,
                "water_H_atoms_1based": ";".join(str(i + 1) for i in water["h"]),
                "candidate_base": base,
                "base_atom_1based": aid,
                "OW_C_A": float(distances[wi]),
                "attack_angle_deg": attack,
                "OW_base_A": da,
                "waterH_base_A": ha,
                "OW_H_base_deg": dha,
                "attack_angle85_135": agate,
                "Hcontact2p8_angle120": hgate,
                "OWbase3p6": dgate,
                "joint_relaxed_gate": agate and hgate and dgate,
                "C_OG_A": cog,
                "C_Nleaving_A": cnl,
                "OW_productamine_A": product,
                "acyl_retained_COG_lt1p8": cog < 1.8,
                "diagnostic_penalty": float(penalty),
            }
            for name, a, b in [
                ("Nalpha_H1", 13905, 13906),
                ("Nalpha_H2", 13905, 13907),
                ("Nleave_HG1", 19929, 13917),
                ("Nleave_HN", 19929, 19937),
            ]:
                row[name + "_A"] = float(
                    np.linalg.norm(
                        image_near(xyz[[b - 1]], xyz[a - 1], box)[0] - xyz[a - 1]
                    )
                )
            rows.append(row)
    return rows


def main() -> None:
    """Screen accepted unique frames at stride five and write diagnostic tables."""
    source = json.loads(AUDIT.read_text())
    topology_path = Path(source["endpoint_audit"]["files"]["source_topology"]["path"])
    _, waters = _topology(topology_path)
    rows, frames, manifests = [], [], []
    for campaign in source["campaigns"]:
        base = Path(campaign["base"])
        paths = []
        if campaign["fork_time_ps"] == 0:
            paths += [
                base / "inputs/endpoint.ncrst",
                base / "heat/trajectory.nc",
                base / "equil/trajectory.nc",
            ]
        paths += [
            base / stage / "trajectory.nc"
            for stage in campaign["new_accepted_segments"]
        ]
        counter = 0
        for path in paths:
            manifests.append({"path": str(path), "sha256": digest(path)})
            if path.parent.name.startswith("extend_"):
                for name in ["status.json", "scientific_acceptance.json"]:
                    pp = path.parent / name
                    manifests.append({"path": str(pp), "sha256": digest(pp)})
            with netcdf_file(path, "r", mmap=True) as nc:
                cv = nc.variables["coordinates"]
                # Map the segment; copy only the selected frame into memory.
                times = np.asarray(nc.variables["time"].data).reshape(-1).copy()
                restart = cv.data.ndim == 2
                for index, time in enumerate(times):
                    if campaign["fork_time_ps"] and time <= campaign["fork_time_ps"]:
                        continue
                    selected = counter % 5 == 0 or (
                        path == Path(campaign["best_native_trajectory"])
                        and index + 1 == campaign["best_native_frame_1based"]
                    )
                    counter += 1
                    if not selected:
                        continue
                    xyz = np.array(cv[:] if restart else cv[index], dtype=float)
                    length = np.array(
                        nc.variables["cell_lengths"][:]
                        if restart
                        else nc.variables["cell_lengths"][index]
                    )
                    angles = np.array(
                        nc.variables["cell_angles"][:]
                        if restart
                        else nc.variables["cell_angles"][index]
                    )
                    if not np.isfinite(xyz).all():
                        raise ValueError(f"Nonfinite coordinates: {path}:{index}")
                    frame = {
                        "campaign": campaign["name"],
                        "trajectory": str(path),
                        "frame_1based": index + 1,
                        "time_ps": float(time),
                    }
                    frames.append(frame)
                    rows.extend(
                        {**frame, **row}
                        for row in measure(
                            xyz, np.concatenate([length, angles]), waters
                        )
                    )
                del cv
    rows.sort(
        key=lambda r: (
            not r["joint_relaxed_gate"],
            not r["attack_angle85_135"],
            r["diagnostic_penalty"],
            r["OW_C_A"],
        )
    )
    if not rows:
        raise ValueError("No near-acyl waters in screened frames")
    output = OUT / "joint_water_candidates.csv"
    with output.open("w", newline="") as stream:
        writer = csv.DictWriter(stream, fieldnames=list(rows[0]))
        writer.writeheader()
        writer.writerows(rows)
    best = []
    for row in rows:
        if not any(
            row["water_O_1based"] == previous["water_O_1based"]
            and row["candidate_base"] == previous["candidate_base"]
            for previous in best
        ):
            best.append(row)
        if len(best) == 12:
            break
    result = {
        "scope": "Fixed prior audit accepted unique frames: stride5 per campaign plus recorded best frame; structural diagnostic only, no full-negative inference",
        "audit_observed_utc": source["observed_utc"],
        "screened_frames": len(frames),
        "water_count": len(waters),
        "near_acyl_water_base_rows": len(rows),
        "joint_relaxed_gate_rows": sum(r["joint_relaxed_gate"] for r in rows),
        "joint_relaxed_gate_rows_by_base": {
            b: sum(r["joint_relaxed_gate"] and r["candidate_base"] == b for r in rows)
            for b in BASES
        },
        "best_distinct_water_base_pairs": best,
        "closest_per_base": {
            b: min(
                (r for r in rows if r["candidate_base"] == b),
                key=lambda r: r["diagnostic_penalty"],
            )
            for b in BASES
        },
        "screened_frame_manifest": frames,
        "source_files": manifests,
        "topology_sha256": digest(topology_path),
        "input_audit_sha256": digest(AUDIT),
        "script_sha256": digest(Path(__file__)),
        "csv_sha256": digest(output),
        "gates": {
            "OW_C_A_max": 6,
            "attack_angle_deg": [85, 135],
            "waterH_base_A_max": 2.8,
            "DHA_deg_min": 120,
            "OW_base_A_max": 3.6,
        },
        "limitations": [
            "Fixed snapshot subset excludes subsequently accepted new segments.",
            "Geometric contacts do not assign catalytic base or establish chemistry.",
            "All water remains MM in source trajectories.",
            "No chemistry, dynamics or free-energy calculation launched.",
        ],
    }
    (OUT / "joint_water_screen.json").write_text(json.dumps(result, indent=2) + "\n")
    LOGGER.info(
        "Screened %d frames; %d rows; %d joint gate hits",
        len(frames),
        len(rows),
        result["joint_relaxed_gate_rows"],
    )


if __name__ == "__main__":
    logging.basicConfig(level=logging.INFO)
    main()
