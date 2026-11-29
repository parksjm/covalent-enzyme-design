"""Audit raw Boltz CIF coordinates and processed arrays without canonicalization."""

from __future__ import annotations

import csv
import hashlib
import itertools
import json
from pathlib import Path

import gemmi
import numpy as np
from scipy.spatial import cKDTree

from assembly_graph import native_protein_graph

ROOT = Path(__file__).resolve().parent
PILOT = ROOT.parent


def digest(path: Path) -> str:
    """Return source-file SHA256."""
    return hashlib.sha256(path.read_bytes()).hexdigest()


def audit(case: Path) -> dict:
    """Summarize source geometry, native identities and cached arrays."""
    receipt = json.loads((case / "native_prediction.json").read_text())
    source = Path(receipt["prediction_cif"])
    model = gemmi.read_structure(str(source))[0]
    chains = {}
    for chain in model:
        if chain.name not in "ABCDEFGH":
            continue
        atoms = [
            (res.seqid.num, atom.name, [atom.pos.x, atom.pos.y, atom.pos.z])
            for res in chain
            for atom in res
            if atom.element.name != "H"
        ]
        xyz = np.asarray([a[2] for a in atoms])
        ca = np.asarray([a[2] for a in atoms if a[1] == "CA"])
        steps = np.linalg.norm(np.diff(ca, axis=0), axis=1)
        chains[chain.name] = dict(
            atoms=atoms,
            xyz=xyz,
            ca=ca,
            summary={
                "chain": chain.name,
                "residues": len(chain),
                "heavy_atoms": len(atoms),
                "ca_step_min": float(steps.min()),
                "ca_step_max": float(steps.max()),
                "ca_steps_outside_2p8_to_4p5": int(
                    ((steps < 2.8) | (steps > 4.5)).sum()
                ),
                "centroid": xyz.mean(axis=0).tolist(),
                "radius_gyration": float(
                    np.sqrt(((xyz - xyz.mean(axis=0)) ** 2).sum(axis=1).mean())
                ),
            },
        )
    pairs = []
    blocks = []
    for a, b in itertools.combinations(chains, 2):
        x, y = chains[a], chains[b]
        distances, _ = cKDTree(y["xyz"]).query(x["xyz"])
        neighbors = cKDTree(x["xyz"]).query_ball_tree(cKDTree(y["xyz"]), 1.0)
        contacts = [(i, j) for i, js in enumerate(neighbors) for j in js]
        ca_d, _ = cKDTree(y["ca"]).query(x["ca"])
        row = {
            "case": case.name,
            "chain_a": a,
            "chain_b": b,
            "minimum_heavy_distance": float(distances.min()),
            "heavy_pairs_under_1A": len(contacts),
            "ca_min_distance": float(ca_d.min()),
            "ca_atoms_with_neighbor_under_1A": int((ca_d < 1).sum()),
            "centroid_distance": float(
                np.linalg.norm(x["xyz"].mean(0) - y["xyz"].mean(0))
            ),
            "same_index_ca_rmsd_no_fit": float(
                np.sqrt(((x["ca"] - y["ca"]) ** 2).sum(1).mean())
            )
            if len(x["ca"]) == len(y["ca"])
            else None,
            "exact_coordinate_duplicate": np.array_equal(x["xyz"], y["xyz"]),
        }
        pairs.append(row)
        count = {}
        for i, j in contacts:
            ra, rb = x["atoms"][i][0], y["atoms"][j][0]
            key = (10 * ((ra - 1) // 10) + 1, 10 * ((rb - 1) // 10) + 1)
            count[key] = count.get(key, 0) + 1
        for (ra, rb), n in sorted(count.items(), key=lambda kv: -kv[1]):
            blocks.append(
                {
                    "case": case.name,
                    "chain_a": a,
                    "block_a_start": ra,
                    "chain_b": b,
                    "block_b_start": rb,
                    "heavy_pairs_under_1A": n,
                }
            )
    processed = case / "runs" / ("boltz_results_" + case.name) / "processed"
    arrays = {}
    for file in sorted(processed.glob("**/*.npz")):
        data = np.load(file, allow_pickle=True)
        arrays[str(file.relative_to(processed))] = {
            k: {
                "shape": data[k].shape,
                "dtype": str(data[k].dtype),
                "sha256": hashlib.sha256(repr(data[k].tolist()).encode()).hexdigest(),
            }
            for k in data.files
        }
    return {
        "case": case.name,
        "source": str(source),
        "source_sha256": digest(source),
        "chains": [x["summary"] for x in chains.values()],
        "pairs": pairs,
        "residue_blocks": blocks,
        "native_processed_arrays": arrays,
        "protein_contact_graph": native_protein_graph(source),
        "checkpoint_sha256": receipt["checkpoint_sha256"],
        "argv": receipt["command"],
    }


def main() -> None:
    """Write complete JSON and concise CSV tables for the two bounded cohorts."""
    reports = []
    for cohort in [
        "original_backbone_matched_20261127",
        "original_backbone_followup_0507_20261128",
    ]:
        for case in sorted((PILOT / cohort / "prediction/cases").iterdir()):
            if (case / "native_prediction.json").exists():
                reports.append(audit(case))
    (ROOT / "assembly_summary.json").write_text(json.dumps(reports, indent=2) + "\n")
    for key in ["pairs", "residue_blocks"]:
        rows = [row for report in reports for row in report[key]]
        with (ROOT / (key + ".csv")).open("w") as handle:
            writer = csv.DictWriter(handle, fieldnames=list(rows[0]))
            writer.writeheader()
            writer.writerows(rows)
    for r in reports:
        severe = sorted(
            [p for p in r["pairs"] if p["heavy_pairs_under_1A"]],
            key=lambda p: -p["heavy_pairs_under_1A"],
        )
        print(
            r["case"],
            sum(x["heavy_pairs_under_1A"] for x in severe),
            [
                (
                    x["chain_a"] + x["chain_b"],
                    x["heavy_pairs_under_1A"],
                    round(x["centroid_distance"], 2),
                    round(x["ca_min_distance"], 2),
                )
                for x in severe[:5]
            ],
        )


if __name__ == "__main__":
    main()
