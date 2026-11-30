"""Render native geometry and confidence without assigning confidence to Amber."""

from __future__ import annotations

import argparse
from collections import Counter
import csv
from datetime import datetime, timezone
import json
from pathlib import Path
from typing import Any

OUT = Path(__file__).resolve().parent
RUN = OUT.parent


def criteria(row: dict[str, Any], tier: str) -> dict[str, bool]:
    """Return five E–S geometric criteria with the required positive phi sign."""
    d1, oxy, low, high, pmin, pmax = {
        "A": (3.2, 3.8, 90.0, 120.0, 70.0, 110.0),
        "B": (3.5, 4.0, 85.0, 125.0, 60.0, 125.0),
    }[tier]
    return {
        "d1": row["d1"] <= d1,
        "d2": row["d2"] <= oxy,
        "d3": row["d3"] <= oxy,
        "BD": low <= row["a_bd"] <= high,
        "positive_phi": pmin <= row["herschlag_phi"] <= pmax,
    }


def best_row(rows: list[dict[str, Any]], site: str) -> dict[str, Any]:
    """Select nearest-d1 diagnostic independently over every ligand and amide."""
    return min(
        (r for r in rows if r["site"] == site),
        key=lambda r: (r["d1"], r["ligand"], r["carbonyl_c"]),
    )


def ipsae_site(
    scores: dict[str, Any], alpha: str, beta: str, ligand: str
) -> dict[str, Any]:
    """Extract both directions and complete upstream raw fields for physical site."""
    result = {}
    for name, protein in [
        ("alpha", {alpha}),
        ("beta", {beta}),
        ("physical_protomer", {alpha, beta}),
        ("whole_protein", set("ABCDEFGH")),
    ]:
        run = {
            "alpha": "chain_pairs",
            "beta": "chain_pairs",
            "physical_protomer": "protomers",
            "whole_protein": "whole_protein",
        }[name]
        matches = [
            r
            for r in scores["runs"][run]["rows"]
            if {
                frozenset(r["raw"]["chn1"].split("+")),
                frozenset(r["raw"]["chn2"].split("+")),
            }
            == {frozenset(protein), frozenset([ligand])}
        ]
        if len(matches) != 1:
            raise ValueError(f"Expected one {name}/{ligand} ipSAE2 row")
        result[name] = matches[0]
    return result


def main(
    native_root: Path | None = None,
    output: Path | None = None,
    expected_cases: int = 6,
    allow_incomplete: bool = False,
) -> None:
    """Generate authoritative JSON and all-site/all-amide CSV review artifacts."""
    run = RUN if native_root is None else native_root
    out = OUT if output is None else output
    out.mkdir(parents=True, exist_ok=True)
    cases, table, all_amides, pymol = [], [], [], []
    failures = {"A": Counter(), "B": Counter()}
    for path in sorted(run.glob("*/assessment.json")):
        assessment = json.loads(path.read_text())
        case = path.parent.name
        native = json.loads(path.with_name("native_prediction.json").read_text())
        score_path = out / "native_ipsae2" / case / "scores.json"
        scores = json.loads(score_path.read_text()) if score_path.exists() else None
        if scores is not None and scores["status"] != "completed":
            raise ValueError(f"Noncompleted scoring: {case}")
        site_rows = []
        for site in assessment["sites"]:
            geometry = site["gate_assignment"] or best_row(
                assessment["all48"], site["canonical_site"]
            )
            checks = {tier: criteria(geometry, tier) for tier in ["A", "B"]}
            confidence = (
                ipsae_site(
                    scores,
                    site["native_alpha"],
                    site["native_beta"],
                    geometry["ligand"],
                )
                if scores
                else None
            )
            row = {
                "case": case,
                "physical_site": site["canonical_site"],
                "native_alpha": site["native_alpha"],
                "native_beta": site["native_beta"],
                "ligand": geometry["ligand"],
                "amide_C_O_N": "/".join(
                    geometry[k] for k in ["carbonyl_c", "carbonyl_o", "leaving_n"]
                ),
                "selection": "positive_phi_AB_assignment"
                if site["gate_assignment"]
                else "nearest_d1_any_ligand_any_amide_diagnostic",
                "positive_phi_Tier": site["Tier"],
                "legacy_abs_phi_tier": geometry["tier"],
                **{
                    k: geometry[k]
                    for k in [
                        "d1",
                        "d2",
                        "d3",
                        "a_bd",
                        "herschlag_phi",
                        "amide_geometry_valid",
                        "nterm_to_leaving_n",
                    ]
                },
                **{
                    f"fail_{t}": "|".join(
                        k for k, valid in checks[t].items() if not valid
                    )
                    for t in ["A", "B"]
                },
                "native_iptm": assessment["confidence"]["iptm"],
                "native_ligand_iptm": assessment["confidence"]["ligand_iptm"],
                "native_ligand_atom_pLDDT": assessment["native_chain_confidence"][
                    geometry["ligand"]
                ]["atom_pLDDT_mean_0_100"],
                "native_protomer_aligned_ipsae2": confidence["physical_protomer"][
                    "protein_aligned_ipsae"
                ]
                if confidence
                else None,
                "native_protomer_ipsae12": confidence["physical_protomer"]["ipsae12"]
                if confidence
                else None,
                "native_protomer_ipsae21": confidence["physical_protomer"]["ipsae21"]
                if confidence
                else None,
                "native_cif": native["prediction_cif"],
            }
            for tier, check in checks.items():
                failures[tier].update(k for k, valid in check.items() if not valid)
            table.append(row)
            site_rows.append(
                {
                    "summary": row,
                    "five_criteria": checks,
                    "ipsae2_all_directions_and_raw_fields": confidence,
                    "selected_full_geometry": geometry,
                    "nearest_d1_anyamide": best_row(
                        assessment["all48"], site["canonical_site"]
                    ),
                }
            )
        all_amides.extend({"case": case, **r} for r in assessment["all48"])
        cases.append(
            {
                "case": case,
                "physically_accepted": assessment["physically_accepted"],
                "positive_phi_AB_assigned": assessment["positive_phi_AB_assigned"],
                "sites": site_rows,
                "native_confidence": assessment["confidence"],
                "physical_pairing": assessment["protein_pairing"]["physical_pairs"],
                "native_cif": native["prediction_cif"],
                "ipsae2_scores": str(score_path),
            }
        )
        pymol.append(f"load {native['prediction_cif']}, {case}_native")
    if not allow_incomplete and (
        len(cases) != expected_cases
        or len(table) != 4 * expected_cases
        or len(all_amides) != 48 * expected_cases
    ):
        raise ValueError("Expected complete cohort site/amide coverage")
    result = {
        "observed_utc": datetime.now(timezone.utc).isoformat(),
        "target_phi_sign": 1,
        "stage": "native",
        "cases": cases,
        "five_criteria_failure_counts_selected24": failures,
        "scoring_completed": all(
            (out / "native_ipsae2" / c["case"] / "scores.json").exists() for c in cases
        ),
        "roles": {
            "d1": "Thr233 OG1 to scissile carbonyl C",
            "d2": "carbonyl O to Phe113 backbone N",
            "d3": "carbonyl O to Asn186 ND2",
            "BD": "Thr233 OG1–carbonyl C–O angle",
            "phi": "unchanged projected Herschlag angle; approved positive sign",
        },
        "interpretation": "Native prediction confidence only; no PA6 activity threshold. Nearest-d1 diagnostic does not assign a passing pose. Amber geometry must be compared separately.",
    }
    for name, value in [("native_full_metrics.json", result)]:
        (out / name).write_text(
            json.dumps(value, indent=2, sort_keys=True, allow_nan=False) + "\n"
        )
    for name, rows in [
        ("native_sites24.csv", table),
        ("native_all_amides288.csv", all_amides),
    ]:
        with (out / name).open("w", newline="") as stream:
            writer = csv.DictWriter(stream, fieldnames=list(rows[0]) if rows else [])
            writer.writeheader()
            writer.writerows(rows)
    (out / "inspect_native_models.pml").write_text(
        "\n".join(pymol) + "\nhide everything\nshow cartoon\nshow sticks, organic\n"
    )


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--native-root", type=Path, default=RUN)
    parser.add_argument("--output", type=Path, default=OUT)
    parser.add_argument("--expected-cases", type=int, default=6)
    parser.add_argument("--allow-incomplete", action="store_true")
    args = parser.parse_args()
    main(args.native_root, args.output, args.expected_cases, args.allow_incomplete)
