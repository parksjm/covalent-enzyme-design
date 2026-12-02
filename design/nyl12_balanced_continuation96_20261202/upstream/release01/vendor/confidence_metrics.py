"""Keep native confidence, physical QC and catalytic pose evidence separate."""

from __future__ import annotations

from collections import defaultdict
import statistics
from typing import Any

SCALARS = (
    "confidence_score",
    "ptm",
    "iptm",
    "ligand_iptm",
    "protein_iptm",
    "complex_plddt",
    "complex_iplddt",
    "complex_pde",
    "complex_ipde",
)
SITES = ("AE", "BF", "CG", "DH")


def summarize(confidence: dict, atoms: list[Any]) -> tuple[dict, dict]:
    """Extract raw global scores and native atom-weighted pLDDT by chain.

    Args:
        confidence: Unmodified native confidence JSON.
        atoms: Native heavy-atom records carrying 0–100 CIF pLDDT values.

    Returns:
        Global scalar values and per-chain atom pLDDT summaries.
    """
    groups: dict[str, list[float]] = defaultdict(list)
    for atom in atoms:
        groups[atom.chain].append(atom.confidence)
    if set(groups) != set("ABCDEFGHIJKL"):
        raise ValueError("Require eight protein and four ligand chains")
    per_chain = {
        chain: {
            "atom_count": len(values),
            "atom_pLDDT_mean_0_100": statistics.mean(values),
            "atom_pLDDT_min_0_100": min(values),
            "atom_pLDDT_max_0_100": max(values),
        }
        for chain, values in groups.items()
    }
    return {key: confidence[key] for key in SCALARS}, per_chain


def four_sites(
    all48: list[dict],
    signed: dict,
    confidence: dict,
    chains: dict[str, str],
    pairing: dict[str, str],
    per_chain: dict,
    physically_accepted: bool,
) -> list[dict]:
    """Retain four sites; nearest unassigned amides remain diagnostic only.

    Args:
        all48: Existing whole-L4 all-amide geometry rows.
        signed: Existing positive-phi assignment gate.
        confidence: Native directed pair confidence matrices.
        chains: Native author-chain to confidence-index mapping.
        pairing: Protein-only physical alpha-to-beta assignment.
        per_chain: Native chain pLDDT summaries.
        physically_accepted: Independent identity, chemistry and assembly gate.

    Returns:
        Four canonical-site records with explicit assignment validity.
    """
    if len(all48) != 48 or len(signed["assigned"]) != 4:
        raise ValueError("Require the established all48/four-site gate")
    output = []
    for index, site in enumerate(SITES):
        assigned = signed["assigned"][index] if physically_accepted else None
        selected = (
            assigned
            if assigned is not None
            else min(
                (row for row in all48 if row["site"] == site), key=lambda row: row["d1"]
            )
        )
        alpha, beta, ligand = site[0], pairing[site[0]], selected["ligand"]
        pair = confidence["pair_chains_iptm"]
        output.append(
            {
                "canonical_site": site,
                "native_alpha": alpha,
                "native_beta": beta,
                "native_ligand": ligand,
                "gate_assignment": assigned,
                "Tier": assigned["tier"] if assigned else "unassigned",
                "nearest_diagnostic_tier": selected["tier"]
                if assigned is None
                else None,
                "selection": "positive_phi_AB_assignment"
                if assigned
                else "nearest_d1_diagnostic_only",
                "phi_deg": selected["herschlag_phi"],
                "d1_A": selected["d1"],
                "d2_A": selected["d2"],
                "d3_A": selected["d3"],
                "BD_deg": selected["a_bd"],
                "ligand_atom_pLDDT_mean_0_100": per_chain[ligand][
                    "atom_pLDDT_mean_0_100"
                ],
                "iptm_alpha_to_ligand": pair[chains[alpha]][chains[ligand]],
                "iptm_ligand_to_alpha": pair[chains[ligand]][chains[alpha]],
                "iptm_beta_to_ligand": pair[chains[beta]][chains[ligand]],
                "iptm_ligand_to_beta": pair[chains[ligand]][chains[beta]],
            }
        )
    return output
