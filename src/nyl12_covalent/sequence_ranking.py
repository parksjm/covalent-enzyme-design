"""Sequence-level descriptive structural triage with repeated Pareto fronts."""

from __future__ import annotations

from collections import defaultdict
from statistics import mean, median
from typing import Any

from .sequence_ranking_normalize import normalize, number


def counts(case: dict[str, Any], stage: str, labels: tuple[str, ...]) -> int | None:
    """Count passing physical sites only when all four sites are observed."""
    sites = [s for s in case["sites"] if s["stage"] == stage]
    if len(sites) != 4 or any(s["tier"] is None for s in sites):
        return None
    return sum(s["tier"] in labels for s in sites)


def fronts(rows: list[dict[str, Any]], objectives: list[str]) -> None:
    """Annotate nondominated fronts in place; objectives are all maximized."""
    remaining = rows[:]
    level = 1
    while remaining:
        front = [
            r
            for r in remaining
            if not any(
                all(other[k] >= r[k] for k in objectives)
                and any(other[k] > r[k] for k in objectives)
                for other in remaining
                if other is not r
            )
        ]
        for row in front:
            row["pareto_front"] = level
            remaining.remove(row)
        level += 1


def build_ranking(
    snapshot: dict[str, Any],
    seeds: list[str],
    catalytic_rows: list[dict[str, Any]] | None = None,
) -> dict[str, Any]:
    """Aggregate paired-seed cases without imputing absent observations.

    Args:
        snapshot: Schema-1 frozen metric input with explicit coordinate stages.
        seeds: Exact independent seeds required for every candidate and WT.
        catalytic_rows: Optional common-reference per-site RMSD observations.

    Returns:
        Sequence ranking, WT benchmarks, and expanded case records.
    """
    cases = normalize(snapshot, seeds)
    rmsd = {}
    for observation in catalytic_rows or []:
        if (
            observation["parent"] == "maximum_bin_primary_01"
            and observation["state"] == "Amber"
        ):
            key = observation["model"], observation["site"]
            if key in rmsd:
                raise ValueError("Duplicate common-reference catalytic RMSD")
            rmsd[key] = number(observation["symmetry_after_backbone_fit_A"])
    for case in cases:
        values = [rmsd.get((case["case"], site)) for site in ("AE", "BF", "CG", "DH")]
        case["catalytic_RMSD_median"] = median(values) if None not in values else None
    use_rmsd = bool(catalytic_rows) and all(
        c["catalytic_RMSD_median"] is not None
        for c in cases
        if c["state"] == "complete"
    )
    grouped = defaultdict(list)
    for case in cases:
        grouped[case["candidate"]].append(case)
    if "WT" not in grouped:
        raise ValueError("WT benchmark is required")
    sequences = []
    for candidate, group in grouped.items():
        row = group[0]
        ab = [counts(c, "Amber_relaxed", ("A", "B")) for c in group]
        aa = [counts(c, "Amber_relaxed", ("A",)) for c in group]
        native = [counts(c, "native", ("A", "B")) for c in group]
        complete = all(c["state"] == "complete" for c in group)
        state = (
            "failed"
            if any(c["state"] == "failed" for c in group)
            else "complete"
            if complete
            else "pending"
        )

        def minimum(key: str) -> float | None:
            values = [c.get(key) for c in group]
            return min(values) if None not in values else None

        def worst(values: list) -> int | None:
            return min(values) if None not in values else None

        bb = [
            number(c.get("Amber_backbone_RMSD_maximum_bin_primary_01")) for c in group
        ]
        sequences.append(
            {
                "candidate": candidate,
                "alias": row["informative_alias"],
                "mutable_positions": row.get("mutable_positions_per_precursor"),
                "actual_substitutions": row.get("actual_substitutions_per_precursor"),
                "required_seeds": len(seeds),
                "complete_seeds": sum(c["state"] == "complete" for c in group),
                "worst_seed_AB": worst(ab),
                "total_AB": sum(ab) if None not in ab else None,
                "worst_seed_A": worst(aa),
                "native_worst_seed_AB": worst(native),
                "pose_recovered": worst(ab) is not None and worst(ab) >= 1,
                "distributed_pose_support": worst(ab) is not None and worst(ab) >= 3,
                "contact5_worst_seed_mean": minimum("contact5_mean"),
                "protein_iptm_worst_seed": minimum("protein_iptm"),
                "alpha_mean_min_direction": mean(
                    c["alpha_min_direction_mean"] for c in group
                )
                if all(c.get("alpha_min_direction_mean") is not None for c in group)
                else None,
                "BB_RMSD_common_reference_range": [min(bb), max(bb)]
                if None not in bb
                else None,
                "catalytic_RMSD": max(c["catalytic_RMSD_median"] for c in group)
                if all(c["catalytic_RMSD_median"] is not None for c in group)
                else None,
                "experimental_eligible": False,
                "pareto_front": None,
                "state": state,
                "protection_status": "unverified_not_in_snapshot",
                "reasons": sorted({r for c in group for r in c["reasons"]}),
            }
        )
    for row in sequences:
        if row["state"] == "complete" and not row["pose_recovered"]:
            row["reasons"].append("pose_not_recovered_each_required_seed")
    wt = next(r for r in sequences if r["candidate"] == "WT")
    for row in sequences:
        a, b = row["worst_seed_AB"], wt["worst_seed_AB"]
        row["WT_delta_worst_AB"] = a - b if a is not None and b is not None else None
        row["WT_like_site_recovery"] = (
            a >= b if a is not None and b is not None else None
        )
    objectives = [
        "worst_seed_AB",
        "worst_seed_A",
        "contact5_worst_seed_mean",
        "protein_iptm_worst_seed",
    ]
    if use_rmsd:
        for row in sequences:
            row["negative_catalytic_RMSD"] = (
                -row["catalytic_RMSD"] if row["catalytic_RMSD"] is not None else None
            )
        objectives.append("negative_catalytic_RMSD")
    eligible = [
        r
        for r in sequences
        if r["candidate"] != "WT" and r["state"] == "complete" and r["pose_recovered"]
    ]
    fronts(eligible, objectives)
    ranked = sorted(
        eligible,
        key=lambda r: (
            r["pareto_front"],
            -r["worst_seed_AB"],
            -r["worst_seed_A"],
            r["catalytic_RMSD"] if use_rmsd else 0,
            -r["contact5_worst_seed_mean"],
            -r["protein_iptm_worst_seed"],
            r["alias"],
        ),
    )
    for index, row in enumerate(ranked, 1):
        row["structural_rank"] = index
    return {
        "schema_version": 1,
        "protocol_version": "positive_phi_paired_seed_pareto_v1",
        "required_seeds": seeds,
        "target_phi_sign": 1,
        "objectives_maximize": objectives,
        "excluded_objectives": {}
        if use_rmsd
        else {"catalytic_RMSD": "missing_common_reference_coverage; globally_excluded"},
        "ranked": ranked,
        "rejections": [
            r for r in sequences if r["candidate"] != "WT" and r not in eligible
        ],
        "WT_benchmark": [wt],
        "cases": cases,
        "limitations": [
            "Ranking is structural triage, not predicted activity or automated nomination.",
            "Protection evidence absent: eligibility remains unverified.",
            "Alpha pair statistic is permutation invariant; pairs are not replicates.",
        ],
    }
