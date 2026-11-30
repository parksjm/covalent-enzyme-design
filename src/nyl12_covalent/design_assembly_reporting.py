"""Retain assembly contacts and native protein confidence without adding filters."""

from __future__ import annotations

import csv
import hashlib
import json
from pathlib import Path
from typing import Any

import numpy as np

from .control_inspection import pdb_atoms


def contact_matrix(path: Path) -> dict[str, Any]:
    """Measure all protein chain C-alpha contacts using the established8Å convention.

    Args:
        path: Canonical mature protein heavy-atom PDB, before or after Amber.

    Returns:
        Symmetric contact-count/minimum-distance matrices; no acceptance decision.
    """
    coordinates = {
        chain: np.asarray(
            [
                xyz
                for (c, _, name), (_, xyz) in pdb_atoms(path).items()
                if c == chain and name == "CA"
            ],
            dtype=float,
        )
        for chain in "ABCDEFGH"
    }
    if any(
        array.ndim != 2 or array.shape[1] != 3 or not np.isfinite(array).all()
        for array in coordinates.values()
    ):
        raise ValueError(
            "Eight nonempty protein CA chains with finite coordinates required"
        )
    chains = list(coordinates)
    counts = [[None] * 8 for _ in chains]
    minimum = [[None] * 8 for _ in chains]
    pairs = []
    for i, left in enumerate(chains):
        for j in range(i + 1, 8):
            right = chains[j]
            delta = coordinates[left][:, None, :] - coordinates[right][None, :, :]
            squared = np.sum(delta * delta, axis=2)
            count = int(np.count_nonzero(squared < 64.0))
            distance = float(np.sqrt(np.min(squared)))
            counts[i][j] = counts[j][i] = count
            minimum[i][j] = minimum[j][i] = distance
            pairs.append(
                {
                    "chain1": left,
                    "chain2": right,
                    "CA_pairs_under8A": count,
                    "minimum_CA_distance_A": distance,
                }
            )
    return {
        "chains": chains,
        "CA_pairs_under8A": counts,
        "minimum_CA_distance_A": minimum,
        "pairs": pairs,
        "definition": "All canonical protein CA pairs strictly below8Å; descriptive only; existing pairing convention cutoff reused",
        "source": str(path),
        "source_sha256": hashlib.sha256(path.read_bytes()).hexdigest(),
    }


def protein_confidence(scores: dict[str, Any]) -> list[dict[str, Any]]:
    """Retain available native protein ipSAE2/ipTM rows and their denominators.

    Args:
        scores: Existing qualified native-only ipSAE2 scores object.

    Returns:
        All existing protein-interface rows, grouped/directional values preserved.
    """
    return [
        {"run": name, **row}
        for name, run in scores["runs"].items()
        for row in run["rows"]
        if row["protein_interface"] is True
    ]


def publish_assembly(
    report_path: Path, score_root: Path, output: Path
) -> dict[str, Any]:
    """Publish native/postAmber contacts and existing native protein confidence.

    Args:
        report_path: Existing qualified finite-cohort final metrics JSON.
        score_root: Existing per-case native ipSAE2 directories.
        output: New dedicated descriptive assembly output directory.

    Returns:
        Sequence-free source-bound report; no thresholds or rank scores added.
    """
    report = json.loads(report_path.read_text())
    native = {case["case"]: case for case in report["native"]["cases"]}
    output.mkdir(parents=True, exist_ok=False)
    rows, cases = [], []
    for case in report["Amber"]:
        if case["status"] != "completed":
            continue
        cid = case["case"]
        matrices = {
            stage: contact_matrix(Path(case["biological_views"][stage]["source"]))
            for stage in ["before", "after"]
        }
        for stage, matrix in matrices.items():
            rows.extend({"case": cid, "stage": stage, **row} for row in matrix["pairs"])
        score_path = score_root / cid / "scores.json"
        if not score_path.exists():
            confidence = {"status": "missing_native_score", "rows": []}
        else:
            scores = json.loads(score_path.read_text())
            confidence = {
                "status": scores["status"],
                "rows": protein_confidence(scores),
                "source": str(score_path),
                "source_sha256": hashlib.sha256(score_path.read_bytes()).hexdigest(),
            }
        cases.append(
            {
                "case": cid,
                "contacts": matrices,
                "native_protein_confidence": confidence,
                "native_global_confidence": native[cid]["native_confidence"],
                "independent_scientific_acceptance_receipt": case["receipt"],
            }
        )
    with (output / "protein_pair_contacts.csv").open("x", newline="") as stream:
        writer = csv.DictWriter(
            stream,
            fieldnames=[
                "case",
                "stage",
                "chain1",
                "chain2",
                "CA_pairs_under8A",
                "minimum_CA_distance_A",
            ],
        )
        writer.writeheader()
        writer.writerows(rows)
    result = {
        "cases": cases,
        "source_report": str(report_path),
        "source_report_sha256": hashlib.sha256(report_path.read_bytes()).hexdigest(),
        "protein_confidence_is_native_only": True,
        "new_acceptance_thresholds": False,
        "new_composite_ranking": False,
        "contact_definition": "Existing8Å CA contact convention; all protein CA atoms; before coordinates are unoptimized canonical native coordinates",
    }
    with (output / "assembly_and_protein_confidence.json").open("x") as stream:
        json.dump(result, stream, indent=2, allow_nan=False)
        stream.write("\n")
    return result
