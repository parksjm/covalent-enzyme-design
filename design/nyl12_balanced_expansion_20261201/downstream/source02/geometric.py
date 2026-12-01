"""Rank matched geometric occupancy while retaining independent confidence/RMSD."""

from __future__ import annotations

from collections import defaultdict
import csv
import hashlib
import json
from pathlib import Path
from statistics import mean
from typing import Any


def rank_models(report: dict[str, Any]) -> list[dict[str, Any]]:
    """Summarize paired accepted endpoints without sequence or activity claims.

    Args:
        report: Qualified final collector object with native and Amber evidence.

    Returns:
        Candidate rows ordered by minimum then total positive-phi A/B occupancy.
        Independent confidence remains a descriptive column, never a tiebreaker.
    """
    confidence = {
        row["case"]: [
            site["summary"]["native_protomer_aligned_ipsae2"] for site in row["sites"]
        ]
        for row in report["native"]["cases"]
    }
    candidates: dict[str, list[dict[str, Any]]] = defaultdict(list)
    for case in report["Amber"]:
        if case["status"] != "completed":
            continue
        metadata = case["cohort_attributes"]
        candidates[metadata["candidate"]].append(case)
    rows = []
    for candidate, cases in candidates.items():
        seeds = [case["cohort_attributes"]["seed"] for case in cases]
        if len(seeds) != len(set(seeds)):
            raise ValueError("Duplicate independent seed in candidate comparison")
        accepted = all(
            case["force_converged"] is True
            and case["chemical_after_accepted"] is True
            and case["endpoint_assembly_accepted"] is True
            for case in cases
        )
        values = [value for case in cases for value in confidence[case["case"]]]
        if any(len(confidence[case["case"]]) != 4 for case in cases):
            raise ValueError("Exactly four physical-site confidence values required")
        complete = len(cases) == 2 and accepted
        counts = [case["after_AB"] for case in cases]
        rows.append(
            {
                "candidate": candidate,
                "independent_seed_count": len(seeds),
                "paired_accepted": complete,
                "minimum_positive_phi_AB_sites": min(counts),
                "total_positive_phi_AB_sites": sum(counts),
                "native_protomer_ipsae2_mean": mean(values)
                if all(value is not None for value in values)
                else None,
                "case_ids": "|".join(sorted(case["case"] for case in cases)),
            }
        )
    rows.sort(
        key=lambda row: (
            not row["paired_accepted"],
            -row["minimum_positive_phi_AB_sites"],
            -row["total_positive_phi_AB_sites"],
            row["candidate"],
        )
    )
    return rows


def publish_ranking(report_path: Path, output: Path) -> list[dict[str, Any]]:
    """Publish sequence-free ranking with independent RMSD tables referenced.

    Args:
        report_path: Accepted qualified aggregate final report.
        output: Existing numerical report directory.

    Returns:
        Explicit geometric ranking rows, including WT as the matched comparator.
    """
    report = json.loads(report_path.read_text())
    if report["status"] not in {"completed", "completed_with_failures"}:
        raise ValueError("Final aggregate report must be terminal")
    for case in report["Amber"]:
        if case["status"] == "completed":
            receipt = json.loads(Path(case["receipt"]).read_text())
            case["endpoint_assembly_accepted"] = receipt["endpoint_assembly_accepted"]
    rows = rank_models(report)
    with (output / "geometric_ranking.csv").open("x", newline="") as handle:
        writer = csv.DictWriter(handle, fieldnames=list(rows[0]))
        writer.writeheader()
        writer.writerows(rows)
    result = {
        "target_phi_sign": 1,
        "ranking_rule": "Paired accepted first; descending minimum then total A/B sites; alphabetical ties",
        "source_report": str(report_path),
        "source_sha256": hashlib.sha256(report_path.read_bytes()).hexdigest(),
        "rows": rows,
        "matched_WT": next(row for row in rows if row["candidate"] == "WT"),
        "RMSD_table": str(output / "all_parent_RMSD/summary.csv"),
        "catalytic_atom_shifts": str(output / "all_parent_RMSD/catalytic_atoms.csv"),
        "claims_improved_activity": False,
        "limitations": [
            "Minimized pose occupancy is not dynamic persistence.",
            "Native ipSAE2 is not relaxed-coordinate confidence.",
            "Broad redesigns do not isolate tail mutation effects.",
            "Maturation requires an independent precursor check.",
        ],
    }
    with (output / "geometric_ranking.json").open("x") as handle:
        json.dump(result, handle, indent=2, allow_nan=False)
        handle.write("\n")
    return rows
