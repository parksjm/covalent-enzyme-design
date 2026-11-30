"""Aggregate cached frame contacts without rereading trajectories."""

from __future__ import annotations

import csv
import json
from collections import defaultdict
from pathlib import Path
from typing import Any


def aggregate(rows: list[dict[str, Any]]) -> dict[str, Any]:
    """Return explicit all-frame and any-amide-bound conditional denominators."""
    output: dict[str, Any] = {"n_all_frames": len(rows)}
    closest = min(rows, key=lambda row: float(row["minimum_A"]))
    for field in ("minimum_A", "protein_atom", "closest_part", "ligand_atom"):
        output[field] = closest[field]
    for label, cutoff in (("all", None), ("bound3.5A", 3.5), ("bound4A", 4)):
        subset = (
            rows
            if cutoff is None
            else [row for row in rows if float(row["nearest_amide_d1_A"]) <= cutoff]
        )
        output[f"{label}_n"] = len(subset)
        for threshold in (2, 3.5, 4, 5):
            contacts = [
                float(row["minimum_A"]) < threshold
                if threshold == 2
                else float(row["minimum_A"]) <= threshold
                for row in subset
            ]
            key = f"{label}_fraction_{'lt' if threshold == 2 else 'le'}_{threshold}A"
            output[key] = sum(contacts) / len(subset) if subset else None
        for part in ("backbone", "sidechain"):
            count = sum(float(row[f"{part}_minimum_A"]) <= 4 for row in subset)
            output[f"{label}_{part}_fraction_le_4A"] = (
                count / len(subset) if subset else None
            )
        output[f"{label}_hbond_fraction"] = (
            sum(row["hbond"] == "True" for row in subset) / len(subset)
            if subset
            else None
        )
    return output


def main() -> None:
    """Write final per-site and pooled tables from the successful native pass."""
    base = Path(__file__).resolve().parent
    source = base / "source_snapshot_retry02/run01"
    output = base / "final_tables"
    output.mkdir(exist_ok=False)
    with (source / "md_sampled_contacts.csv").open() as stream:
        rows = list(csv.DictReader(stream))
    grouped: dict[tuple[str, int], list] = defaultdict(list)
    pooled: dict[int, list] = defaultdict(list)
    for row in rows:
        n = int(row["canonical_residue"])
        grouped[row["site"], n].append(row)
        pooled[n].append(row)
    tables = {
        "per_site": [
            {"site": site, "canonical_residue": n, **aggregate(group)}
            for (site, n), group in grouped.items()
        ],
        "pooled_four_sites": [
            {"canonical_residue": n, **aggregate(group)} for n, group in pooled.items()
        ],
    }
    for name, table in tables.items():
        with (output / f"{name}.csv").open("x", newline="") as stream:
            writer = csv.DictWriter(stream, fieldnames=list(table[0]))
            writer.writeheader()
            writer.writerows(table)
    (output / "summary.json").write_text(
        json.dumps(
            {
                "source_evidence": str(source / "evidence.json"),
                "site_frames": 1000,
                "sites": 4,
                "pooled_site_frames": 4000,
                "denominator_caution": "Four sites share one trajectory and are not four independent replicas; no convergence claim",
                "bound_gate": "minimum Thr233OG1 distance to any of 3 internal amide Cs <=3.5/4 A, diagnostic only",
                "clash_caution": "<2 A means close-heavy flag; TS233 intended reactive OG1-C bond must not be interpreted as a nonbonded clash",
                "tables": tables,
            },
            indent=2,
        )
        + "\n"
    )


if __name__ == "__main__":
    main()
