#!/usr/bin/env python3
"""Rank a frozen Nyl12 metric snapshot with paired seeds and nested sites."""

from __future__ import annotations

import argparse
import csv
import hashlib
import json
import logging
from pathlib import Path

from nyl12_covalent.sequence_ranking import build_ranking
from nyl12_covalent.sequence_ranking_evidence import overlay_acceptance


def main() -> None:
    """Write authoritative JSON and readable sequence/case/site CSV evidence."""
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--input", type=Path, required=True)
    parser.add_argument("--output", type=Path, required=True)
    parser.add_argument("--catalytic-rmsd", type=Path)
    parser.add_argument("--acceptance-report", type=Path)
    parser.add_argument("--sequence-pool", type=Path)
    parser.add_argument("--generation-manifest", type=Path)
    parser.add_argument("--seeds", nargs="+", default=["2026113003", "2026113004"])
    args = parser.parse_args()
    payload = args.input.read_bytes()
    rmsd_rows = (
        list(csv.DictReader(args.catalytic_rmsd.open()))
        if args.catalytic_rmsd
        else None
    )
    snapshot = json.loads(payload)
    acceptance_hashes = (
        overlay_acceptance(snapshot, args.acceptance_report)
        if args.acceptance_report
        else {}
    )
    result = build_ranking(snapshot, args.seeds, rmsd_rows)
    result["policy"] = {
        "scope": "explicit_frozen_schema1_cohort; current_tail48_not_automatic_future_cohort_compatibility",
        "independent_unit": "prediction_seed; four sites nested",
        "pose_recovered": "at_least_one_A_or_B_in_each_required_seed",
        "distributed_pose_support": "at_least_three_A_or_B_in_each_required_seed; operational_triage_not_catalytic_law",
        "WT_like_site_recovery": "descriptive_worst_seed_AB_comparison_not_ranking_gate",
        "nomination": "PI_review_required; ranking_not_activity_prediction",
    }
    result["acceptance_evidence_sha256"] = acceptance_hashes
    if bool(args.sequence_pool) != bool(args.generation_manifest):
        parser.error(
            "--sequence-pool and --generation-manifest must be provided together"
        )
    if args.sequence_pool:
        from nyl12_covalent.sequence_ranking_selection import qualify_pool

        result["private_sequence_qualification"] = qualify_pool(
            result, args.sequence_pool, args.generation_manifest
        )
    if args.catalytic_rmsd:
        result["catalytic_rmsd_input"] = {
            "path": str(args.catalytic_rmsd.resolve()),
            "sha256": hashlib.sha256(args.catalytic_rmsd.read_bytes()).hexdigest(),
        }
    result["input"] = {
        "path": str(args.input.resolve()),
        "sha256": hashlib.sha256(payload).hexdigest(),
    }
    root = Path(__file__).resolve().parents[1]
    sources = [
        Path(__file__),
        *[
            root / "src/nyl12_covalent" / name
            for name in (
                "sequence_ranking.py",
                "sequence_ranking_normalize.py",
                "sequence_ranking_evidence.py",
                "relay_any_amide.py",
            )
        ],
    ]
    result["source_sha256"] = {
        str(p.relative_to(root)): hashlib.sha256(p.read_bytes()).hexdigest()
        for p in sources
    }
    args.output.mkdir(parents=True, exist_ok=False)
    (args.output / "ranking_authoritative.json").write_text(
        json.dumps(result, indent=2, allow_nan=False) + "\n"
    )

    def write(name: str, rows: list[dict]) -> None:
        fields = list(dict.fromkeys(k for row in rows for k in row))
        with (args.output / name).open("w") as handle:
            writer = csv.DictWriter(handle, fieldnames=fields)
            writer.writeheader()
            writer.writerows(
                {
                    k: json.dumps(v)
                    if isinstance(v, (list, dict))
                    else "not_available"
                    if v is None
                    else v
                    for k, v in row.items()
                }
                for row in rows
            )

    shortlist_fields = [
        "structural_rank",
        "alias",
        "mutable_positions",
        "actual_substitutions",
        "complete_seeds",
        "worst_seed_AB",
        "worst_seed_A",
        "catalytic_RMSD",
        "contact5_worst_seed_mean",
        "protein_iptm_worst_seed",
        "pareto_front",
        "protection_status",
    ]
    write(
        "shortlist.csv", [{k: r[k] for k in shortlist_fields} for r in result["ranked"]]
    )
    for key, name in (
        ("ranked", "ranked.csv"),
        ("rejections", "rejections.csv"),
        ("WT_benchmark", "WT_benchmark.csv"),
    ):
        write(name, result[key])
    write(
        "case_details.csv",
        [{k: v for k, v in c.items() if k != "sites"} for c in result["cases"]],
    )
    write(
        "site_details.csv",
        [
            {"case": c["case"], "candidate": c["candidate"], "seed": c["seed"], **s}
            for c in result["cases"]
            for s in c["sites"]
        ],
    )
    for size in (12, 24, 48):
        if args.sequence_pool:
            write(
                f"panel_{size}_diversity_qualified.csv",
                result["private_sequence_qualification"]["panels"][str(size)],
            )
        else:
            write(f"panel_{size}_provisional_rank_only.csv", result["ranked"][:size])
    (args.output / "README.md").write_text(
        "# Frozen structural ranking\n\nPaired independent seeds; four nested physical sites per model. "
        "Positive phi, chemically valid, all-amide A/B recovery. Repeated Pareto fronts; no composite weights. "
        "Missing observations stay unavailable; failed and pending candidates are retained separately. "
        "Catalytic RMSD uses chemically equivalent labels after whole-protein backbone fit to maximum_bin_primary_01 when complete; otherwise excluded globally. See JSON objective fields. "
        "Panels contain at most K scored designs, WT separate. Without a private pool, diversity is unchecked and panels are provisional rank only. "
        "Protection and diversity status are explicit in ranking_authoritative.json. Native ligand confidence is a four-unique-ligand model statistic, "
        "never assigned to relaxed ligands. Ranking does not predict activity or nominate experiments.\n"
    )
    logging.basicConfig(level=logging.INFO)
    logging.info(
        "Wrote %d ranked designs, %d unranked designs",
        len(result["ranked"]),
        len(result["rejections"]),
    )


if __name__ == "__main__":
    main()
