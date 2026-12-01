"""Normalize frozen structural evidence without treating sites as replicates."""

from __future__ import annotations

import math
from collections import defaultdict
from statistics import mean
from typing import Any

SITES = ("AE", "BF", "CG", "DH")
STAGES = ("native", "Amber_relaxed")
# Exact A/B cutoffs from relay_any_amide.TIERS; positive sign is an extra gate.
TIERS = (
    ("A", 3.2, 3.8, 90.0, 120.0, 70.0, 110.0),
    ("B", 3.5, 4.0, 85.0, 125.0, 60.0, 125.0),
)


def number(value: Any) -> float | None:
    """Return a finite numeric observation, preserving absent values as None."""
    if value in (None, "", "not_available"):
        return None
    result = float(value)
    return result if math.isfinite(result) else None


def truth(value: Any) -> bool:
    """Recognize explicit boolean true only."""
    return value is True or value == "True"


def tier(row: dict[str, Any]) -> str:
    """Apply registered A/B thresholds to valid positive-phi amides."""
    keys = ("d1", "d2", "d3", "a_bd", "herschlag_phi")
    values = [number(row.get(k)) for k in keys]
    if not truth(row.get("amide_geometry_valid")) or None in values:
        return "reject"
    d1, d2, d3, angle, phi = values
    if phi <= 0:
        return "reject"
    for label, reach, oxy, amin, amax, pmin, pmax in TIERS:
        if (
            d1 <= reach
            and max(d2, d3) <= oxy
            and amin <= angle <= amax
            and pmin <= phi <= pmax
        ):
            return label
    return "reject"


def best_site(rows: list[dict[str, Any]]) -> dict[str, Any]:
    """Select the best tier across all ligands/registers, counting a site once."""
    if not rows:
        return {"tier": None, "availability": "missing", "tested_amides": 0}

    def key(row: dict[str, Any]) -> tuple:
        return (
            {"A": 0, "B": 1, "reject": 2}[tier(row)],
            number(row.get("d1")) if number(row.get("d1")) is not None else math.inf,
            sum(number(row.get(k)) or math.inf for k in ("d2", "d3")),
            tuple(
                str(row.get(k, ""))
                for k in ("ligand", "carbonyl_c", "carbonyl_o", "leaving_n")
            ),
        )

    chosen = min(rows, key=key)
    return {
        **chosen,
        "tier": tier(chosen),
        "availability": "available",
        "tested_amides": len(rows),
    }


def normalize(
    snapshot: dict[str, Any], required_seeds: list[str]
) -> list[dict[str, Any]]:
    """Normalize cases and nested sites from an explicit schema-1 snapshot.

    Args:
        snapshot: Frozen authoritative metrics document.
        required_seeds: Prospective comparison seed identities.

    Returns:
        One case record per candidate and required seed, including missing cases.
    """
    if snapshot["schema_version"] != 1 or snapshot["target_phi_sign"] != 1:
        raise ValueError("Require schema_version=1 and target_phi_sign=+1")
    rows = snapshot["tables"]["cases_wide.csv"]
    indexed = {}
    for row in rows:
        key = row["candidate"], str(row["seed"])
        if key in indexed:
            raise ValueError(f"Duplicate candidate/seed: {key}")
        if key[1] not in required_seeds:
            raise ValueError(f"Unexpected seed {key[1]}; configure explicitly")
        indexed[key] = row
    amides = defaultdict(list)
    registers = {}
    for row in snapshot["tables"]["all_amide_assignments.csv"]:
        atoms = tuple(row[k] for k in ("carbonyl_c", "carbonyl_o", "leaving_n"))
        if row.get("monomer_boundary"):
            register = {
                k: row[k] for k in ("monomer_boundary", "hypothetical_fragment_lengths")
            }
            if atoms in registers and registers[atoms] != register:
                raise ValueError("Conflicting source-atom register mapping")
            registers[atoms] = register
        amides[row["case"], row["stage"], row["site"]].append(row)
    groups = defaultdict(dict)
    for row in snapshot.get("native_group_scores", []):
        if row["group_kind"] == "contact5":
            key = row["case"], row["ligand_native"]
            if key in groups["seen"]:
                raise ValueError("Duplicate native ligand contact5 score")
            groups["seen"][key] = True
            groups[row["case"]][row["ligand_native"]] = number(row.get("score_12"))
    alpha = defaultdict(list)
    for row in snapshot.get("native_alpha_pairs", []):
        a, b = number(row.get("ipsae12")), number(row.get("ipsae21"))
        alpha[row["case"]].append({"pair": row["chn1"] + row["chn2"], "12": a, "21": b})
    cases = []
    for candidate in sorted({r["candidate"] for r in rows}):
        prototype = next(r for r in rows if r["candidate"] == candidate)
        for seed in required_seeds:
            row = indexed.get((candidate, seed))
            if row is None:
                cases.append(
                    {
                        "candidate": candidate,
                        "seed": seed,
                        "case": None,
                        "informative_alias": prototype["informative_alias"],
                        "state": "pending",
                        "reasons": ["missing_required_seed"],
                        "sites": [],
                    }
                )
                continue
            sites = []
            for stage in STAGES:
                for site in SITES:
                    selected = best_site(amides[row["case"], stage, site])
                    atoms = tuple(
                        selected.get(k)
                        for k in ("carbonyl_c", "carbonyl_o", "leaving_n")
                    )
                    sites.append(
                        {
                            **selected,
                            **registers.get(atoms, {}),
                            "site": site,
                            "stage": stage,
                        }
                    )
            reasons = []
            gatekeys = (
                "native_physically_accepted",
                "force_converged",
                "chemical_accepted",
                "assembly_accepted",
            )
            for k in gatekeys:
                if not truth(row.get(k)):
                    reasons.append(
                        k + ("_missing" if row.get(k) in (None, "") else "_failed")
                    )
            scores = groups[row["case"]]
            contact = (
                mean(scores.values())
                if len(scores) == 4 and None not in scores.values()
                else None
            )
            protein = number(row.get("native_confidence_protein_iptm"))
            for name, value in (
                ("contact5_four_unique_ligands", contact),
                ("protein_iptm", protein),
            ):
                if value is None:
                    reasons.append(name + "_missing")
            if any(s["tier"] is None for s in sites):
                reasons.append("site_geometry_missing")
            failed = any(
                "failed" in str(row.get(k, "")).lower()
                for k in ("prediction", "amber", "native_qc", "endpoint_qc")
            ) or any(r.endswith("_failed") for r in reasons)
            pairs = alpha[row["case"]]
            pair_complete = len(pairs) == 6 and all(
                p["12"] is not None and p["21"] is not None for p in pairs
            )
            cases.append(
                {
                    **row,
                    "seed": seed,
                    "state": "failed"
                    if failed
                    else "pending"
                    if reasons
                    else "complete",
                    "reasons": reasons,
                    "protection_status": "unverified_not_in_snapshot",
                    "sites": sites,
                    "contact5_mean": contact,
                    "protein_iptm": protein,
                    "alpha_pairs": pairs,
                    "alpha_min_direction_mean": mean(
                        min(p["12"], p["21"]) for p in pairs
                    )
                    if pair_complete
                    else None,
                }
            )
    return cases
