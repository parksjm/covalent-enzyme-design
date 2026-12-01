"""Normalize finite balanced-cohort evidence into the qualified Pareto contract."""

from __future__ import annotations

import csv
import json
from pathlib import Path
from typing import Any

from nyl12_covalent.sequence_ranking import build_ranking
from nyl12_covalent.sequence_ranking_evidence import overlay_acceptance


def publish(output: Path, cohort: dict[str, Any]) -> dict[str, Any]:
    """Rank matched seeds with native contact unions and all-amide geometry."""
    metrics = output / "metrics"
    report = json.loads((metrics / "final_full_metrics.json").read_text())
    native = {r["case"]: r for r in report["native"]["cases"]}
    metadata = json.loads((output / "cohort_metadata.json").read_text())
    rows = []
    for item in metadata["cases"]:
        name = item["case_id"]
        observation = native.get(name, {})
        rows.append(
            {
                "case": name,
                "candidate": item["candidate"],
                "seed": item["seed"],
                "informative_alias": item["candidate"],
                "native_physically_accepted": observation.get("physically_accepted"),
                "native_confidence_protein_iptm": observation.get(
                    "native_confidence", {}
                ).get("protein_iptm"),
            }
        )
    amides = []
    with (metrics / "native_all_amides.csv").open() as handle:
        amides.extend({**r, "stage": "native"} for r in csv.DictReader(handle))
    for row in json.loads((metrics / "Amber_all_amides.json").read_text()):
        stage = {"after": "Amber_relaxed", "before": "Amber_before"}.get(
            row["stage"], row["stage"]
        )
        amides.append({**row, "stage": stage})
    scores = metrics / "contact_union"
    snapshot = {
        "schema_version": 1,
        "target_phi_sign": 1,
        "tables": {"cases_wide.csv": rows, "all_amide_assignments.csv": amides},
        "native_group_scores": json.loads((scores / "ligand_scores.json").read_text()),
        "native_alpha_pairs": json.loads((scores / "alpha_pairs.json").read_text()),
    }
    hashes = overlay_acceptance(snapshot, metrics / "final_full_metrics.json")
    rmsd = list(
        csv.DictReader((metrics / "all_parent_RMSD/catalytic_sites.csv").open())
    )
    result = build_ranking(snapshot, ["2026113003", "2026113004"], rmsd)
    result["acceptance_evidence_sha256"] = hashes
    result["cohort_case_count"] = len(cohort["cases"])
    result["limitation"] = (
        "Protection/diversity require generation receipt review; structural rank is not activity."
    )
    for name, value in (
        ("metrics_authoritative.json", snapshot),
        ("ranking_authoritative.json", result),
    ):
        with (metrics / name).open("x") as handle:
            json.dump(value, handle, indent=2, allow_nan=False)
            handle.write("\n")
    fields = [
        "candidate",
        "worst_seed_AB",
        "worst_seed_A",
        "catalytic_RMSD",
        "contact5_worst_seed_mean",
        "protein_iptm_worst_seed",
        "pareto_front",
    ]
    with (metrics / "shortlist.csv").open("x") as handle:
        writer = csv.DictWriter(handle, fields)
        writer.writeheader()
        writer.writerows({k: r.get(k) for k in fields} for r in result["ranked"])
    return result


def publish_combined(output: Path, baseline: Path) -> dict[str, Any]:
    """Join qualified tail48 and balanced144 contracts, adopting matched WT once."""
    current = output / "metrics"
    old = json.loads((baseline / "metrics_authoritative.json").read_text())
    new = json.loads((current / "metrics_authoritative.json").read_text())
    overlay_acceptance(
        old,
        Path(
            "/data/jpc/covalent-enzyme-design/design/nyl12_tail_pilot_20261129/downstream/release04/metrics/final_full_metrics.json"
        ),
    )
    names = {r["case"] for r in new["tables"]["cases_wide.csv"]}
    joined = {"schema_version": 1, "target_phi_sign": 1, "tables": {}}
    for key in ("cases_wide.csv", "all_amide_assignments.csv"):
        joined["tables"][key] = [
            r for r in old["tables"][key] if r["case"] not in names
        ] + new["tables"][key]
    for key in ("native_group_scores", "native_alpha_pairs"):
        joined[key] = [r for r in old[key] if r["case"] not in names] + new[key]
    rmsd = {}
    for path in (
        baseline / "catalytic_RMSD_all_parents.csv",
        current / "all_parent_RMSD/catalytic_sites.csv",
    ):
        for row in csv.DictReader(path.open()):
            rmsd[tuple(row[k] for k in ("model", "site", "parent", "state"))] = row
    result = build_ranking(joined, ["2026113003", "2026113004"], list(rmsd.values()))
    result["scope"] = (
        "tail48 plus balanced144, matched WT adopted once; other historical cohorts excluded"
    )
    result["limitation"] = (
        "Protection/diversity must be verified from generation receipts before nomination."
    )
    with (current / "combined_ranking_authoritative.json").open("x") as handle:
        json.dump(result, handle, indent=2, allow_nan=False)
        handle.write("\n")
    return result
