"""Pure per-site comparison of accepted before/after Amber geometry."""

from __future__ import annotations
from collections import Counter
from pathlib import Path
from typing import Any
from render_metrics import best_row, criteria


def summarize_relaxed_sites(
    case: str,
    native_cif: str,
    after: dict[str, Any],
    before: dict[str, Any],
    model: Path,
    failure_counts: dict[str, Counter[str]],
) -> tuple[list[dict[str, Any]], list[dict[str, Any]], list[dict[str, Any]]]:
    """Return all four selected rows, complete geometry and pass-state changes.

    Args:
        case: Exact case identity.
        native_cif: Native predictor coordinate path for provenance only.
        after: Positive-phi after-relaxation all-amide gate.
        before: Matched before-relaxation all-amide gate.
        model: Qualified relaxed coordinate export.
        failure_counts: Explicit accumulator for selected-site criterion counts.

    Returns:
        Four selected site-table rows, detailed reports and before/after changes.
    """
    rows, selected, changes = [], [], []
    for physical_site, assignment in zip(
        after["assigned_site_order"], after["assigned"], strict=True
    ):
        r = (
            assignment
            if assignment is not None
            else best_row(after["all_amide_site_rows"], physical_site)
        )
        checks = {t: criteria(r, t) for t in ["A", "B"]}
        for tier, check in checks.items():
            failure_counts[tier].update(k for k, valid in check.items() if not valid)
        row = {
            "stage": "Amber_relaxed",
            "case": case,
            "physical_site": physical_site,
            "native_alpha": physical_site[0],
            "native_beta": physical_site[1],
            "ligand": r["ligand"],
            "amide_C_O_N": "/".join(
                r[k] for k in ["carbonyl_c", "carbonyl_o", "leaving_n"]
            ),
            "selection": "positive_phi_AB_assignment"
            if assignment
            else "nearest_d1_any_ligand_any_amide_diagnostic",
            "positive_phi_Tier": r["tier"] if assignment else "unassigned",
            "legacy_abs_phi_tier": r["tier"],
            **{
                k: r[k]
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
                f"fail_{t}": "|".join(k for k, valid in checks[t].items() if not valid)
                for t in ["A", "B"]
            },
            "native_cif": native_cif,
            "relaxed_pdb": str(model),
            "confidence_note": "Confidence exists only in separately labelled native rows; no postrelaxation confidence calculated",
        }
        rows.append(row)
        selected.append({"summary": row, "full_geometry": r, "five_criteria": checks})
        changes.append(
            {
                "physical_site": physical_site,
                "before_AB": before["assigned"][
                    before["assigned_site_order"].index(physical_site)
                ]
                is not None,
                "after_AB": assignment is not None,
            }
        )
    return rows, selected, changes
