"""Add register-agnostic conditional contacts to the frozen tail audit."""

from __future__ import annotations

import csv
import json
import logging
from pathlib import Path

import MDAnalysis as mda
import numpy as np
from MDAnalysis.lib.distances import distance_array

from contact_core import canonical_residues, ligand_groups
from run_audit import write_csv

LOG = logging.getLogger(__name__)


def amide_distances(
    oxygen: np.ndarray, ligand: mda.AtomGroup, box: np.ndarray | None
) -> np.ndarray:
    """Return distances to three internal amide Cs, excluding terminal acid."""
    carbons = ligand.residues[:3].atoms.select_atoms("name C")
    if len(carbons) != 3:
        raise ValueError("Expected exactly three internal L4 amide carbons")
    return distance_array(np.asarray(oxygen).reshape(1, 3), carbons.positions, box=box)[
        0
    ]


def main() -> None:
    """Stream the same 1000 frames then stratify existing contact records."""
    base = Path(__file__).resolve().parent
    first = base / "source_snapshot/run01"
    evidence = json.loads((first / "evidence.json").read_text())
    config = evidence["config"]
    out = base / "register_agnostic_run01"
    out.mkdir(exist_ok=False)
    for record in evidence["inputs"]:
        stat = Path(record["path"]).stat()
        if (stat.st_size, stat.st_mtime_ns) != (record["size"], record["mtime_ns"]):
            raise ValueError("Frozen input identity changed")
    universe = mda.Universe(config["topology"], config["trajectories"])
    mapped = canonical_residues(universe, config["expected_sequence"], True)
    ligands = ligand_groups(universe)
    assignment = evidence["datasets"]["WT_MD_100ns_replica01"]["site_ligand_assignment"]
    geometry, lookup = [], {}
    for ts in universe.trajectory[range(9, 10000, 10)]:
        for i, beta in enumerate("EFGH"):
            oxygen = mapped[beta, 233].atoms.select_atoms("name OG1").positions[0]
            distances = amide_distances(oxygen, ligands[assignment[i]], ts.dimensions)
            site = "ABCD"[i] + beta
            row = {
                "frame": ts.frame,
                "native_time_ps": ts.time,
                "site": site,
                "nearest_amide_d1_A": float(distances.min()),
                "nearest_amide_monomer": int(distances.argmin()) + 1,
                "amide1_d1_A": float(distances[0]),
                "amide2_d1_A": float(distances[1]),
                "amide3_d1_A": float(distances[2]),
            }
            geometry.append(row)
            lookup[ts.frame, site] = row
    write_csv(out / "all_amide_geometry.csv", geometry)
    with (first / "md_sampled_contacts.csv").open() as stream:
        contacts = list(csv.DictReader(stream))
    summary = []
    for site in ("AE", "BF", "CG", "DH"):
        for residue in range(221, 236):
            rows = [
                r
                for r in contacts
                if r["site"] == site and int(r["canonical_residue"]) == residue
            ]
            row = {"site": site, "canonical_residue": residue, "n_frames": len(rows)}
            for cutoff in (3.5, 4):
                bound = [
                    r
                    for r in rows
                    if lookup[int(r["frame"]), site]["nearest_amide_d1_A"] <= cutoff
                ]
                row[f"bound_anyamide_le_{cutoff}A_n"] = len(bound)
                for label, subset in (("all", rows), (f"bound{cutoff}A", bound)):
                    for threshold in (2, 3.5, 4, 5):
                        values = np.array([float(r["minimum_A"]) for r in subset])
                        row[
                            f"{label}_contact{'lt' if threshold == 2 else 'le'}{threshold}A"
                        ] = (
                            float(
                                np.mean(
                                    values < threshold
                                    if threshold == 2
                                    else values <= threshold
                                )
                            )
                            if subset
                            else None
                        )
                    for part in ("backbone", "sidechain"):
                        row[f"{label}_{part}_contact4A"] = (
                            float(
                                np.mean(
                                    [float(r[f"{part}_minimum_A"]) <= 4 for r in subset]
                                )
                            )
                            if subset
                            else None
                        )
                    row[f"{label}_hbond_fraction"] = (
                        float(np.mean([r["hbond"] == "True" for r in subset]))
                        if subset
                        else None
                    )
            summary.append(row)
    write_csv(out / "conditional_contact_summary.csv", summary)
    metadata = {
        "source_evidence": str(first / "evidence.json"),
        "primary_bound_gate": "Thr233 OG1 minimum distance to any of three internal amide carbonyl Cs <=3.5 or4 A, diagnostic only, not catalytic Tier acceptance",
        "all_frames": 1000,
        "ligands": 4,
        "assignment": assignment,
        "scientific_limitations": evidence["scientific_acceptance"]["limitations"],
        "occlusion": "Heavy atom <2 A clash separately counted; contact or H bond alone does not prove blocking or activity loss",
    }
    (out / "evidence.json").write_text(json.dumps(metadata, indent=2) + "\n")
    LOG.info("Completed nearest-amide conditional contacts")


if __name__ == "__main__":
    logging.basicConfig(level=logging.INFO)
    main()
