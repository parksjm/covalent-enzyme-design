#!/usr/bin/env python3
"""Compile existing Nyl12 structural reports without running scientific engines."""

from __future__ import annotations

import argparse
import csv
import hashlib
import json
from datetime import datetime, timezone
from pathlib import Path
from typing import Any

ROOT = Path("/data/jpc/covalent-enzyme-design")
OUT = ROOT / "analysis/nyl12_design_metrics_20261130"
MORNING = ROOT / "analysis/nyl12_tail_morning_20261130"
BEST = ROOT / "design/nyl12_tail_pilot_20261129/downstream/release04/metrics"
SOURCES: dict[str, str] = {}


def read(path: Path) -> Any:
    """Read an evidence file and retain its digest."""
    SOURCES[str(path)] = hashlib.sha256(path.read_bytes()).hexdigest()
    if path.suffix == ".csv":
        return list(csv.DictReader(path.open()))
    return json.loads(path.read_text())


def write_csv(name: str, rows: list[dict[str, Any]]) -> None:
    """Write a rectangular table with explicit unavailable cells."""
    fields = list(dict.fromkeys(k for row in rows for k in row))
    with (OUT / name).open("w") as handle:
        writer = csv.DictWriter(handle, fieldnames=fields)
        writer.writeheader()
        for row in rows:
            writer.writerow(
                {
                    k: row.get(k, "not_available")
                    if row.get(k) not in ("", None)
                    else "not_available"
                    for k in fields
                }
            )


def main() -> None:
    """Join existing case/site reports while preserving stage and source semantics."""
    global OUT
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--native-score-directory", type=Path)
    parser.add_argument("--output", type=Path, default=OUT)
    args = parser.parse_args()
    OUT = args.output
    OUT.mkdir(parents=True, exist_ok=True)
    cases = {r["case"]: r for r in read(MORNING / "model_comparison.csv")}
    best = read(BEST / "final_full_metrics.json")
    manifest = read(
        ROOT / "design/nyl12_tail_pilot_20261129/generation_preparation/manifest.json"
    )
    attrs = best["cohort_attributes"]
    rmsd: dict[tuple[str, str, str], dict[str, Any]] = {}
    catalytic: dict[tuple[str, str, str, str], dict[str, Any]] = {}
    amides: dict[tuple[str, ...], dict[str, Any]] = {}
    sites: dict[tuple[str, str, str], dict[str, Any]] = {}
    for folder in (MORNING, BEST):
        for r in read(folder / "all_parent_RMSD/summary.csv"):
            rmsd[r["model"], r["state"], r["parent"]] = r
        for r in read(folder / "all_parent_RMSD/catalytic_sites.csv"):
            catalytic[r["model"], r["state"], r["parent"], r["site"]] = r
        for r in read(folder / "native_all_amides.csv"):
            r = {**r, "stage": "native"}
            amides[r["case"], r["stage"], r["site"], r["ligand"], r["carbonyl_c"]] = r
        for r in read(folder / "Amber_all_amides.json"):
            r = {
                **r,
                "stage": {
                    "before": "Amber_before",
                    "after": "Amber_relaxed",
                    "Amber_relaxed": "Amber_relaxed",
                    "Amber_before": "Amber_before",
                }[r["stage"]],
            }
            amides[r["case"], r["stage"], r["site"], r["ligand"], r["carbonyl_c"]] = r
    for r in read(BEST / "combined_sites.csv"):
        sites[r["case"], r["physical_site"], r["stage"]] = r
    for r in read(BEST / "native_sites.csv"):
        sites[r["case"], r["physical_site"], "native"] = {**r, "stage": "native"}
    for item in best["Amber"]:
        for r in item.get("sites", []):
            row = r["summary"]
            sites[row["case"], row["physical_site"], row["stage"]] = row
        case = cases[item["case"]]
        case.update(
            before_AB=item.get("before_AB"),
            after_AB=item.get("after_AB"),
            amber=item["status"],
        )
    native = read(MORNING / "native_full_metrics.json")
    native_cases = {r["case"]: r for r in native["cases"]}
    native_cases.update({r["case"]: r for r in best["native"]["cases"]})
    for case, row in cases.items():
        profile = row["profiles"]
        row["mutable_positions_per_precursor"] = (
            0
            if row["candidate"] == "WT"
            else manifest["profiles"][profile]["counts"]["mutable"]
        )
        row["actual_substitutions_per_precursor"] = row["mutation_count"]
        if row["candidate"] != "WT":
            t9 = "fix" if profile in ("control101", "L235_only") else "var"
            l235 = "fix" if profile in ("control101", "tail_only") else "var"
            row["informative_alias"] = (
                f"N12-v{row['mutable_positions_per_precursor']}-T9{t9}-L235{l235}-{int(row['candidate'].split('_')[1]):02d}"
            )
        else:
            row["informative_alias"] = "WT"
        row["source_parent"] = attrs.get(case, {}).get("source_parent")
        row["native_physically_accepted"] = native_cases.get(case, {}).get(
            "physically_accepted", "not_available"
        )
        row["scientific_claim"] = (
            "structural_quality_only; no_affinity_or_activity_improvement_claim"
        )
        row["coverage_state"] = (
            "completed"
            if row.get("amber") == "completed"
            else "pending_or_failed_Amber"
        )
        for key, value in (
            native_cases.get(case, {}).get("native_confidence", {}).items()
        ):
            if not isinstance(value, (dict, list)):
                row["native_confidence_" + key] = value
        parent = attrs.get(case, {}).get("source_parent") or read(
            MORNING / "completed_source_parents.json"
        ).get(row["candidate"])
        if not parent:
            parent = row.get("source_parents", "")
        row["source_parent_for_RMSD"] = parent or "WT_no_generation_parent"
        for (model, stage, comparison), metric in rmsd.items():
            if model == case:
                row[f"{stage}_backbone_RMSD_A__{comparison}"] = metric[
                    "tetramer_backbone_rmsd_A"
                ]
                if parent == comparison:
                    row[f"{stage}_source_parent_backbone_RMSD_A"] = metric[
                        "tetramer_backbone_rmsd_A"
                    ]
    long_rows = []
    for case in cases:
        for site in ("AE", "BF", "CG", "DH"):
            for stage in ("native", "Amber_before", "Amber_relaxed"):
                r = dict(sites.get((case, site, stage), {}))
                if stage == "Amber_before":
                    original = sites.get((case, site, "native"), {})
                    carbonyl = original.get("amide_C_O_N", "").split("/")[0]
                    key = (case, stage, site, original.get("ligand"), carbonyl)
                    if key in amides:
                        r = {
                            **amides[key],
                            "selection": "native_diagnostic_amide_mapped_to_canonical_before",
                            "positive_phi_Tier": "unassigned",
                        }
                r.update(case=case, physical_site=site, stage=stage, target_phi_sign=1)
                r["metric_availability"] = (
                    "available" if len(r) > 4 else "pending_or_not_available"
                )
                if stage != "native":
                    r = {
                        k: v
                        for k, v in r.items()
                        if not (
                            k.startswith("native_")
                            and k not in ("native_alpha", "native_beta", "native_cif")
                        )
                    }
                state = "native" if stage in ("native", "Amber_before") else "Amber"
                parent = cases[case]["source_parent_for_RMSD"]
                c = catalytic.get((case, state, parent, site), {})
                r.update(
                    {
                        f"source_parent_catalytic_{k}": v
                        for k, v in c.items()
                        if k.endswith("_A")
                    }
                )
                long_rows.append(r)
    group_scores = []
    alpha_scores = []
    if args.native_score_directory is not None:
        group_scores = read(args.native_score_directory / "ligand_scores.csv")
        alpha_scores = read(args.native_score_directory / "alpha_pairs.csv")
        write_csv("native_group_ligand_scores.csv", group_scores)
        write_csv("native_protein_alpha_pairs.csv", alpha_scores)
        for score in group_scores:
            if score["coordinate_stage"] != "native":
                raise ValueError("Native confidence join requires native coordinates")
            if score["case"] not in cases:
                raise ValueError("Score case is outside the declared cohort")
            label = f"native_{score['group_kind']}_{score['ligand_native']}"
            row = cases[score["case"]]
            for name in ("score_12", "score_21", "n0_12", "n0_21", "d0_12", "d0_21"):
                row[label + "_" + name] = score[name]
            for site_row in long_rows:
                if (
                    site_row["case"] == score["case"]
                    and site_row["stage"] == "native"
                    and site_row["physical_site"] == score.get("physical_site_native")
                    and site_row.get("ligand") == score["ligand_native"]
                ):
                    for name in (
                        "score_12",
                        "score_21",
                        "n0_12",
                        "n0_21",
                        "d0_12",
                        "d0_21",
                    ):
                        site_row["native_" + score["group_kind"] + "_" + name] = score[
                            name
                        ]
        for score in alpha_scores:
            row = cases[score["case"]]
            for name in (
                "ipsae",
                "ipsae12",
                "ipsae21",
                "native_iptm12",
                "native_iptm21",
            ):
                row[f"native_alpha_{score['chn1']}{score['chn2']}_{name}"] = score[name]
    for row in cases.values():
        row["native_group_score_availability"] = (
            "available"
            if any(s["case"] == row["case"] for s in group_scores)
            else "pending_native_score_batch"
        )
    rows = list(cases.values())
    write_csv("cases_wide.csv", rows)
    write_csv("sites_by_stage.csv", long_rows)
    master = [
        {
            **cases[r["case"]],
            **r,
            "confidence_coordinate_stage": "native_only",
            "geometry_coordinate_stage": r["stage"],
        }
        for r in long_rows
    ]
    write_csv("all_metrics_by_site.csv", master)
    write_csv("all_amide_assignments.csv", list(amides.values()))
    write_csv("backbone_RMSD_all_parents.csv", list(rmsd.values()))
    write_csv("catalytic_RMSD_all_parents.csv", list(catalytic.values()))
    payload = {
        "schema_version": 1,
        "observed_utc": datetime.now(timezone.utc).isoformat(),
        "target_phi_sign": 1,
        "missing_value_csv": "not_available; never a numerical zero",
        "source_sha256": SOURCES,
        "counts": {
            "cases": len(rows),
            "Amber_completed": sum(r["amber"] == "completed" for r in rows),
            "native_cases_in_report": len(native_cases),
            "native_group_scored_cases": len({s["case"] for s in group_scores}),
            "site_stage_rows": len(long_rows),
        },
        "limitations": [
            "Current campaign includes unfinished/failed cases explicitly.",
            "Nearest-d1 native diagnostic assignments are not positive-phi passes.",
            "Amber_before represents canonical pre-minimization coordinates, not identical native bytes.",
            "WT has no generation parent; compare its RMSD to explicitly named reference parents.",
            "Native PAE confidence is unavailable after Amber; no transferred post-Amber confidence.",
            "No new structures or sequences generated; existing source reports only.",
        ],
        "native_group_scores": group_scores,
        "native_alpha_pairs": alpha_scores,
        "tables": {
            "all_metrics_by_site.csv": master,
            "cases_wide.csv": rows,
            "sites_by_stage.csv": long_rows,
            "all_amide_assignments.csv": list(amides.values()),
        },
    }
    (OUT / "metrics_authoritative.json").write_text(
        json.dumps(payload, indent=2) + "\n"
    )
    schema = {
        "schema_version": 1,
        "primary_keys": {
            "all_metrics_by_site.csv": ["case", "physical_site", "stage"],
            "cases_wide.csv": ["case"],
            "sites_by_stage.csv": ["case", "physical_site", "stage"],
            "all_amide_assignments.csv": [
                "case",
                "stage",
                "site",
                "ligand",
                "carbonyl_c",
            ],
        },
        "units": {"distances_and_RMSD": "angstrom", "angles": "degree"},
        "missing": "not_available",
        "source_hashes": "metrics_authoritative.json:source_sha256",
    }
    (OUT / "schema.json").write_text(json.dumps(schema, indent=2) + "\n")


if __name__ == "__main__":
    main()
