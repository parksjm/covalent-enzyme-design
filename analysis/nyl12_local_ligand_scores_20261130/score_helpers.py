"""Native contact membership and official directional-score adapter."""

from __future__ import annotations

from dataclasses import asdict
from typing import Any

import numpy as np
from ipsae.contacts import contact_units
from ipsae.objects import build_objects
from ipsae.scores import score_direction


def contacts(geometry: dict[str, Any], protein: str, ligand: str) -> dict[str, Any]:
    """Return exact heavy-atom distances and contact counts at both radii."""
    p, lig = geometry[protein], geometry[ligand]
    distances, _ = lig.tree.query(p.xyz, workers=1)
    result = {"protein_chain": protein, "min_heavy_distance_A": float(distances.min())}
    for radius in (5, 8):
        pu, lu = contact_units(p, lig, radius)
        result.update(
            {
                f"protein_residues_{radius}A": len(pu),
                f"ligand_atoms_{radius}A": len(lu),
                f"atom_pairs_{radius}A": int(p.tree.count_neighbors(lig.tree, radius)),
                f"contact_{radius}A": bool(pu),
            }
        )
    return result


def directions(data: Any, chains: list[str], ligand: str) -> dict[str, Any]:
    """Score whole selected chains versus whole ligand without atom censoring."""
    if not chains:
        return {"score_status": "undefined_empty_contact_group"}
    objects = build_objects(
        data.tokens,
        groups=["+".join(chains) + "=ProteinUnion"] if len(chains) > 1 else [],
    )
    left = (
        next(o for o in objects if o.mol == "ProteinUnion")
        if len(chains) > 1
        else next(o for o in objects if o.chn == chains[0])
    )
    right = next(o for o in objects if o.chn == ligand and o.kind == "chain")
    result: dict[str, Any] = {
        "score_status": "defined",
        "protein_object_key": list(left.key),
        "ligand_object_key": list(right.key),
    }
    for suffix, a, b in (("12", left, right), ("21", right, left)):
        value = score_direction(
            data.pae,
            data.tokens,
            a.indices,
            b.indices,
            b.type,
            set(),
            protein_min_d0=1.0,
            include_chain=True,
        )
        for key, item in asdict(value).items():
            if key != "ncontact":
                result[f"{key}_{suffix}"] = item
    result["ligand_n_units"] = len(right.indices)
    result["protein_n_frames"] = int(data.tokens.iloc[left.indices].frame_valid.sum())
    return result


def parity(actual: Any, legacy: list[dict[str, Any]]) -> int:
    """Require all legacy rows to match official current results numerically."""
    indexed = {(r.chn1, r.mol1, r.chn2, r.mol2): r for r in actual.itertuples()}
    checked = 0
    for entry in legacy:
        old = entry["raw"]
        row = indexed[(old["chn1"], old["mol1"], old["chn2"], old["mol2"])]
        for key in ("ipsae12", "ipsae21"):
            value = getattr(row, key)
            if old[key] == "NA":
                assert value is None or np.isnan(value)
            else:
                assert abs(value - float(old[key])) <= 5.1e-7, (key, value, old[key])
            checked += 1
    return checked
