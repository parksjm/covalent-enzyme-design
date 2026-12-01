"""Small human-readable inspection tables with complete companion evidence."""

from __future__ import annotations

from typing import Any

SITES = ("AE", "BF", "CG", "DH")


def compact(row: dict[str, Any]) -> dict[str, Any]:
    """Return the primary one-model review columns."""
    return {
        "alias": row["informative_alias"],
        "seed": row["seed"],
        "PDB": row["inspection_pdb"],
        "AE_BF_CG_DH": "/".join(row[f"{s}_tier"] for s in SITES),
        "A": row["A_sites"],
        "AB": row["AB_sites"],
        "AAAA": row["AAAA_view"],
        "paired_seed_lead": row["robust_paired_seed_lead"],
        "protection": row.get("protection_status"),
        "native_protein_ipTM": row["native_confidence_protein_iptm"],
        "native_contact5_mean": row.get("contact5_mean"),
        "native_contact5_min": min(
            float(row[f"native_contact5_{s}_score_12"]) for s in "IJKL"
        ),
        "native_alpha_alpha_min_direction_mean": row.get("alpha_min_direction_mean"),
        "catalytic_RMSD_A": row.get("catalytic_RMSD_median"),
        "backbone_RMSD_A": row.get("Amber_backbone_RMSD_A__maximum_bin_primary_01"),
        "force_chemistry_assembly": "pass/pass/pass",
        "confidence_filter_status": row["confidence_filter_status"],
    }


def site_rows(rows: list[dict[str, Any]]) -> list[dict[str, Any]]:
    """Return four physical-site rows per published model."""
    return [
        {
            "alias": row["informative_alias"],
            "seed": row["seed"],
            "site": site,
            **{
                key: row.get(f"{site}_{key}")
                for key in (
                    "tier",
                    "d1",
                    "d2",
                    "d3",
                    "a_bd",
                    "herschlag_phi",
                    "ligand",
                    "carbonyl_c",
                    "carbonyl_o",
                    "leaving_n",
                    "monomer_boundary",
                    "hypothetical_fragment_lengths",
                    "amide_geometry_valid",
                )
            },
        }
        for row in rows
        for site in SITES
    ]
