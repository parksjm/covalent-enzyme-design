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
        "selected_carbonyls_AE_BF_CG_DH": "/".join(
            row[f"{s}_inspection_carbonyl_c"] for s in SITES
        ),
        "acyl_plus_leaving_AE_BF_CG_DH": "/".join(
            row[f"{s}_products_acyl_leaving"] for s in SITES
        ),
        "signed_phi_deg_AE_BF_CG_DH": "/".join(
            f"{float(row[f'{s}_herschlag_phi']):+.2f}" for s in SITES
        ),
        "nearest_carbonyls_AE_BF_CG_DH": "/".join(
            row[f"{s}_nearest_carbonyl_c"] for s in SITES
        ),
        "nearest_products_AE_BF_CG_DH": "/".join(
            row[f"{s}_nearest_products_acyl_leaving"] for s in SITES
        ),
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
                    "register_index_from_carboxylate_end",
                    "register_index_from_amino_end",
                    "acyl_fragment_monomers",
                    "leaving_fragment_monomers",
                    "register_label",
                    "register_label_convention",
                    "phi_sign",
                    "target_phi_sign",
                    "inspection_carbonyl_c",
                    "native_carbonyl_c",
                    "source_carbonyl_c",
                    "carboxyl_terminus_c",
                    "amino_terminus_n",
                    "nearest_carbonyl_c",
                    "nearest_herschlag_phi",
                    "nearest_register_label",
                    "nearest_products_acyl_leaving",
                )
            },
        }
        for row in rows
        for site in SITES
    ]
