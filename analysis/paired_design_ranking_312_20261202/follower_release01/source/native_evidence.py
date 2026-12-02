"""Recover exact native directional metrics from existing qualified score files."""

from __future__ import annotations

from itertools import combinations
from typing import Any
from pathlib import Path

from adapter import Inputs
from nyl12_covalent.design_assembly_confidence import interface_rows


def collect_native(
    inputs: Inputs, candidates: set[str]
) -> dict[str, list[dict[str, Any]]]:
    """Extract ligand unions and separate pure-alpha versus protomer interfaces.

    Args:
        inputs: Joined source-pinned cohort evidence.
        candidates: Candidate IDs requiring complete detailed native evidence.

    Returns:
        Native metric tables with explicit molecule groups and both directions.
    """
    interfaces, contacts, confidence = [], [], []
    for case, item in inputs.selected.items():
        if item["row"]["candidate"] not in candidates or item["native"] is None:
            continue
        native = item["native"]
        scores = inputs.load(Path(native["ipsae2_scores"]))
        common = {
            "case": case,
            "candidate": item["row"]["candidate"],
            "seed": str(item["row"]["seed"]),
            "coordinate_stage": "native",
        }
        confidence.append({**common, **native["native_confidence"]})
        summaries = [s["summary"] for s in native["sites"]]
        interfaces.extend({**common, **r} for r in interface_rows(scores, summaries))
        alpha = sorted(native["physical_pairing"])
        for left, right in combinations(alpha, 2):
            matches = [
                r
                for r in scores["runs"]["chain_pairs"]["rows"]
                if r["raw"]["chn1"] == left and r["raw"]["chn2"] == right
            ]
            if len(matches) != 1:
                raise ValueError("Pure alpha interface score missing or duplicated")
            r = matches[0]
            interfaces.append(
                {
                    **common,
                    "interface_kind": "alpha_alpha",
                    "physical_interface": f"{left}/{right}",
                    "direction12": f"{left}->{right}",
                    "direction21": f"{right}->{left}",
                    "ipsae2_12": r["ipsae12"],
                    "ipsae2_21": r["ipsae21"],
                    "chain_pair_ipTM_12_mean": r["raw"]["native_iptm12"],
                    "chain_pair_ipTM_21_mean": r["raw"]["native_iptm21"],
                }
            )
        contacts.extend(
            {
                **common,
                **r,
                "direction12": "protein_union_aligned_to_ligand",
                "direction21": "ligand_aligned_to_protein_union",
            }
            for r in item["metrics"].get("native_group_scores", [])
            if r["case"] == case
        )
    return {
        "protein_interfaces": interfaces,
        "native_ligand_contacts": contacts,
        "native_confidence": confidence,
    }
