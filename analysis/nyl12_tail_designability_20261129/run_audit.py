"""Reproduce the bounded static and chronological WT tail-contact audit."""

from __future__ import annotations

import csv
import hashlib
import json
import logging
from collections import defaultdict
from datetime import datetime, timezone
from pathlib import Path

import MDAnalysis as mda
import numpy as np
from MDAnalysis.lib.distances import distance_array

from contact_core import (
    assign_ligands,
    canonical_residues,
    contact_row,
    ligand_groups,
    polar_inventory,
)

LOG = logging.getLogger(__name__)
ROOT = Path(__file__).resolve().parents[2]
OUT = Path(__file__).resolve().parent / "run01"


def digest(path: Path) -> dict:
    """Hash a completed input incrementally and record filesystem identity."""
    before = path.stat()
    sha = hashlib.sha256()
    with path.open("rb") as stream:
        for block in iter(lambda: stream.read(8 * 1024 * 1024), b""):
            sha.update(block)
    after = path.stat()
    if (before.st_size, before.st_mtime_ns) != (after.st_size, after.st_mtime_ns):
        raise ValueError(f"Input changed during hashing: {path}")
    return {
        "path": str(path),
        "size": after.st_size,
        "mtime_ns": after.st_mtime_ns,
        "sha256": sha.hexdigest(),
    }


def write_csv(path: Path, rows: list[dict]) -> None:
    """Write nonempty tabular evidence with explicit column names."""
    with path.open("x", newline="") as stream:
        writer = csv.DictWriter(stream, fieldnames=list(rows[0]))
        writer.writeheader()
        writer.writerows(rows)


def collect(
    universe: mda.Universe,
    expected: str,
    label: str,
    amber: bool,
    frames: range | list[int],
) -> tuple[list, list, dict]:
    """Collect mapped residue contacts and scissile attack distances."""
    mapped = canonical_residues(universe, expected, amber)
    groups = ligand_groups(universe)
    universe.trajectory[0]
    box = universe.dimensions if amber else None
    assignment = assign_ligands(mapped, groups, box)
    targets = [
        (a + b, a if n <= 232 else b, n)
        for a, b in zip("ABCD", "EFGH", strict=True)
        for n in range(221, 236)
    ]
    polar = {}
    if amber:
        for site, chain, n in targets:
            group = groups[assignment["ABCD".index(site[0])]]
            pd, pa = polar_inventory(mapped[chain, n].atoms)
            ld, la = polar_inventory(group)
            polar[site, n] = pd, pa, ld, la
    rows, geometry = [], []
    for ts in universe.trajectory[list(frames)]:
        box = ts.dimensions if amber else None
        if amber and (box is None or np.any(box[:3] <= 0)):
            raise ValueError("Native periodic box missing")
        for site, chain, n in targets:
            ligand_id = assignment["ABCD".index(site[0])]
            row = {
                "dataset": label,
                "frame": ts.frame,
                "native_time_ps": ts.time,
                "site": site,
                "chain": chain,
                "canonical_residue": n,
                "ligand_index": ligand_id,
                "ligand_occupancy_scope": "occupied"
                if amber or site == "AE"
                else "remote_copy_to_single_AE_ligand",
            }
            row.update(
                contact_row(
                    mapped[chain, n], groups[ligand_id], box, polar.get((site, n))
                )
            )
            rows.append(row)
        for i, beta in enumerate("EFGH"):
            ligand = groups[assignment[i]]
            thr = mapped[beta, 233].atoms.select_atoms("name OG1")
            carbon = ligand.residues[1].atoms.select_atoms("name C")
            amides = ligand.residues[:3].atoms.select_atoms("name C")
            nearest = float(
                distance_array(thr.positions, amides.positions, box=box).min()
            )
            geometry.append(
                {
                    "dataset": label,
                    "frame": ts.frame,
                    "site": "ABCD"[i] + beta,
                    "nearest_amide_d1_A": nearest,
                    "d1_OG1_C_A": float(
                        distance_array(thr.positions, carbon.positions, box=box)[0, 0]
                    ),
                }
            )
        if len(geometry) % 400 == 0:
            LOG.info("%s processed %s frames", label, len(geometry) // 4)
    d1_lookup = {(g["frame"], g["site"]): g["nearest_amide_d1_A"] for g in geometry}
    for row in rows:
        row["nearest_amide_d1_A"] = d1_lookup[row["frame"], row["site"]]
    metadata = {
        "ligand_count": len(groups),
        "site_ligand_assignment": assignment,
        "ligand_amber_resids": [g.residues.resids.tolist() for g in groups],
        "native_frame_count": len(universe.trajectory),
        "sampled_frames": len(geometry) // 4,
        "has_explicit_hydrogen_bond_analysis": amber,
    }
    return rows, geometry, metadata


def summarize(rows: list[dict]) -> list[dict]:
    """Aggregate frame fractions with explicit denominators and closest atom."""
    grouped = defaultdict(list)
    for row in rows:
        grouped[row["dataset"], row["site"], row["canonical_residue"]].append(row)
    results = []
    for (dataset, site, residue), group in grouped.items():
        closest = min(group, key=lambda r: r["minimum_A"])
        values = np.array([r["minimum_A"] for r in group])
        row = {
            "dataset": dataset,
            "site": site,
            "canonical_residue": residue,
            "resname": closest["resname"],
            "n_frames": len(group),
            "minimum_A": float(values.min()),
            "median_A": float(np.median(values)),
            "closest_protein_atom": closest["protein_atom"],
            "closest_part": closest["closest_part"],
            "closest_ligand_atom": closest["ligand_atom"],
        }
        for cutoff in (2, 3.5, 4, 5):
            row[f"fraction_{'lt' if cutoff == 2 else 'le'}_{cutoff}A"] = float(
                np.mean(values < cutoff if cutoff == 2 else values <= cutoff)
            )
        for part in ("backbone", "sidechain"):
            part_values = [r[f"{part}_minimum_A"] for r in group]
            row[f"{part}_fraction_le_4A"] = float(np.mean(np.array(part_values) <= 4))
        for cutoff in (3.5, 4):
            bound = [r for r in group if r["nearest_amide_d1_A"] <= cutoff]
            row[f"anyamide_d1_le_{cutoff}A_n_frames"] = len(bound)
            row[f"contact4A_given_anyamide_d1_le_{cutoff}A"] = (
                float(np.mean([r["minimum_A"] <= 4 for r in bound])) if bound else None
            )
        row["hbond_fraction"] = (
            None
            if closest["hbond"] is None
            else float(np.mean([r["hbond"] for r in group]))
        )
        results.append(row)
    return results


def main() -> None:
    """Run the predeclared static and 100 ps-stride native WT audit."""
    OUT.mkdir(exist_ok=False)
    config = json.loads((Path(__file__).parent / "inputs.json").read_text())
    evidence = {
        "observed_utc": datetime.now(timezone.utc).isoformat(),
        "config": config,
        "inputs": [],
        "datasets": {},
    }
    inputs = {Path(p) for p in config["static"].values()}
    inputs.update(Path(p) for p in config["trajectories"])
    inputs.add(Path(config["topology"]))
    for path in sorted(inputs):
        LOG.info("Hashing %s (%s bytes)", path, path.stat().st_size)
        evidence["inputs"].append(digest(path))
    all_rows, all_geometry = [], []
    for label, path in config["static"].items():
        data = collect(
            mda.Universe(path), config["expected_sequence"], label, False, [0]
        )
        rows, geometry, metadata = data
        all_rows.extend(rows)
        all_geometry.extend(geometry)
        evidence["datasets"][label] = metadata
    write_csv(OUT / "static_contacts.csv", all_rows)
    universe = mda.Universe(config["topology"], config["trajectories"])
    if len(universe.trajectory) != 10000:
        raise ValueError("Expected exactly 10,000 native 10 ps production frames")
    data = collect(
        universe,
        config["expected_sequence"],
        "WT_MD_100ns_replica01",
        True,
        range(9, 10000, 10),
    )
    rows, geometry, metadata = data
    all_rows.extend(rows)
    all_geometry.extend(geometry)
    evidence["datasets"]["WT_MD_100ns_replica01"] = metadata
    write_csv(OUT / "md_sampled_contacts.csv", rows)
    write_csv(OUT / "contact_summary.csv", summarize(all_rows))
    write_csv(OUT / "scissile_d1_geometry.csv", all_geometry)
    evidence["scientific_acceptance"] = {
        "mapping": "Exact WT sequence, all four alpha 232 / beta 96 copies",
        "microstate": "ASP272/ASP274; all four beta Thr233 N have H1/H2, OG1 has HG1",
        "PBC": "Native triclinic minimum-image distances, no fragment wrapping",
        "sampling": "Unbiased native chronological 100 ps stride; 1000 frames over 100 ns, no burnin removed; one replica only",
        "bound_diagnostic": "minimum Thr233 OG1 distance to all three internal amide carbonyl Cs <=3.5 or4 A; not catalytic Tier acceptance",
        "Hbond": "Explicit topology bonds; N/O donor, conservative oxygen-only acceptor; D-A<=3.5 A, H-A<=2.5 A, D-H-A>=150 deg",
        "limitations": "Frame fractions are descriptive, autocorrelated; no uncertainty or sampling convergence claim; H-bond inventory omits N acceptors; static heavy-only TS parents have one AE ligand; d1 alone is not full catalytic Tier acceptance",
    }
    for record in evidence["inputs"]:
        stat = Path(record["path"]).stat()
        if (stat.st_size, stat.st_mtime_ns) != (record["size"], record["mtime_ns"]):
            raise ValueError("Completed input changed during read-only analysis")
    (OUT / "evidence.json").write_text(json.dumps(evidence, indent=2) + "\n")
    LOG.info("Completed %s contact rows", len(all_rows))


if __name__ == "__main__":
    logging.basicConfig(level=logging.INFO)
    main()
