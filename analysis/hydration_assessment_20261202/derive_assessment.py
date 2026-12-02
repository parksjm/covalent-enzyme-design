"""Derive a frozen, descriptive four-replica hydration comparison."""

from __future__ import annotations

from collections import Counter
import csv
from datetime import datetime, timezone
import hashlib
import json
from pathlib import Path

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np

ROOT = Path(__file__).resolve().parent


def _longest(values: list[bool]) -> int:
    longest = current = 0
    for value in values:
        current = current + 1 if value else 0
        longest = max(longest, current)
    return longest


def _summarize(frames: list[dict], child_to_parent: dict[int, int]) -> dict:
    nearest = [min(f["waters"], key=lambda w: w["O_C_A"]) for f in frames]
    index = min(range(len(nearest)), key=lambda i: nearest[i]["O_C_A"])
    closest = dict(frame=index, time_ps=frames[index]["time_ps"], **nearest[index])
    closest["water_parent_oxygen"] = child_to_parent[closest["water_child_oxygen"]]
    identities = Counter(w["water_child_oxygen"] for w in nearest)
    donor = [
        any(
            w["one_water_relay"]
            and w["one_water_relay"]["product_donor_to_water"]["accepted"]
            for w in f["waters"]
        )
        for f in frames
    ]
    rows = [w for f in frames for w in f["waters"]]
    return {
        "frames": len(frames),
        "saved_interval_ps": 0.05,
        "time_ps": [frames[0]["time_ps"], frames[-1]["time_ps"]],
        "nearest_distance_range_A": [
            min(w["O_C_A"] for w in nearest),
            max(w["O_C_A"] for w in nearest),
        ],
        "nearest_angle_range_deg": [
            min(w["attack_angle_deg"] for w in nearest),
            max(w["attack_angle_deg"] for w in nearest),
        ],
        "nearest_identity_counts": [
            {
                "child_oxygen": k,
                "parent_oxygen": child_to_parent[k],
                "frames": v,
                "longest_consecutive_frames": _longest(
                    [w["water_child_oxygen"] == k for w in nearest]
                ),
            }
            for k, v in identities.items()
        ],
        "closest_same_frame_geometry": closest,
        "attack_distance_frames": sum(
            any(w["O_C_A"] <= 3.5 for w in f["waters"]) for f in frames
        ),
        "attack_angle_frames_within_8A": sum(
            any(95 <= w["attack_angle_deg"] <= 125 for w in f["waters"]) for f in frames
        ),
        "attack_only_NAC_frames": sum(
            any(w["near_attack"] for w in f["waters"]) for f in frames
        ),
        "joint_attack_base_frames": sum(
            bool(f["joint_attack_base_candidates"]) for f in frames
        ),
        "water_donor_base_contacts": dict(
            Counter(
                k
                for w in rows
                for k, c in w["water_donor_base"].items()
                if c["accepted"]
            )
        ),
        "product_donor_to_water_frames": sum(donor),
        "product_donor_longest_consecutive_frames": _longest(donor),
        "one_water_relay_frames": sum(
            any(
                w["one_water_relay"]
                and (
                    w["one_water_relay"]["Nalpha_water_product_joint"]
                    or w["one_water_relay"]["product_water_Nalpha_joint"]
                )
                for w in f["waters"]
            )
            for f in frames
        ),
    }


def main() -> None:
    """Write the assessment, comparison table, and matched-horizon figure."""
    bundle = json.loads((ROOT / "evidence_bundle.json").read_text())
    files = bundle["files"]
    branches = [
        f"{state}_seed{seed:02d}"
        for state in ("retained", "removed")
        for seed in (1, 2)
    ]
    report = {
        "created_utc": datetime.now(timezone.utc).isoformat(),
        "native_observation_utc": bundle["observed_utc"],
        "native_root": bundle["root"],
        "comparison": "First 5 ps production after excluded 1 ps heat and 5 ps equilibration",
        "interpretation": "No attack-compatible water in any of four matched replicas; no promising catalytic water yet.",
        "gates": {
            "O_C_max_A": 3.5,
            "attack_angle_deg": [95, 125],
            "base_D_A_max_A": 3.5,
            "base_H_A_max_A": 2.5,
            "D_H_A_min_deg": 140,
        },
        "all_waters_MM": True,
        "sampling_converged": False,
        "limitations": [
            "Short correlated local sampling; no rate or barrier inference.",
            "Nearest-water identity persistence is residence near a site, not catalytic persistence.",
            "No water meets either attack distance or angle: further water relay searches cannot rescue this attack gate.",
            "Waters beyond 8 A omitted from sidecar tables, but cannot satisfy O-C <= 3.5 A.",
            "Running stage partial outputs are process evidence only and excluded from science.",
        ],
        "replicas": {},
    }
    fig, axes = plt.subplots(2, 1, figsize=(9, 6), sharex=True, layout="constrained")
    table = []
    for i, branch in enumerate(branches):
        state = branch.split("_")[0]
        mapping = files[f"states/{state}/atom_map.json"]["data"]["parent_to_child"]
        reverse = {int(c): int(p) for p, c in mapping.items()}
        reports = {
            v["data"]["stage"]: v["data"]
            for p, v in files.items()
            if p.startswith(f"product_base_sidecar/results/{branch}_")
        }
        matched = reports["production_01"]["frames"]
        stages = {s: _summarize(d["frames"], reverse) for s, d in reports.items()}
        full = [
            f
            for s in sorted(reports)
            if s.startswith("production_")
            for f in reports[s]["frames"]
        ]
        chem = [
            f["chemistry"]
            for p, v in files.items()
            if p.startswith(branch + "/production_")
            and p.endswith("scientific_acceptance.json")
            for f in v["data"]["frames"]
        ]
        acceptance = [
            v["data"]
            for p, v in files.items()
            if p.startswith(branch + "/") and p.endswith("scientific_acceptance.json")
        ]
        summary = _summarize(matched, reverse)
        report["replicas"][branch] = {
            "matched_first_5ps": summary,
            "all_accepted_production": _summarize(full, reverse),
            "stages_separately": stages,
            "all_accepted_process_gates": all(
                a["process_accepted"] for a in acceptance
            ),
            "all_accepted_chemical_retention": all(
                a["chemical_retention_accepted"] for a in acceptance
            ),
            "effective_total_e": [
                a["electronic"]["effective_total_e"] for a in acceptance
            ],
            "production_bond_ranges_A": {
                k: [min(c[k] for c in chem), max(c[k] for c in chem)] for k in chem[0]
            },
            "composition": files[f"states/{state}/audit.json"]["data"],
        }
        closest = summary["closest_same_frame_geometry"]
        row = {
            "replica": branch,
            "frames": len(matched),
            "water_parent_O": closest["water_parent_oxygen"],
            "water_child_O": closest["water_child_oxygen"],
            "min_OC_A": closest["O_C_A"],
            "same_frame_angle_deg": closest["attack_angle_deg"],
            "Nalpha_Owater_A": closest["water_donor_base"]["Nalpha"][
                "donor_acceptor_A"
            ],
            "productN_Owater_A": (
                closest["product_amine"]["donor_acceptor_A"]
                if closest["product_amine"]
                else None
            ),
            "attack_NAC_frames": summary["attack_only_NAC_frames"],
            "joint_base_frames": summary["joint_attack_base_frames"],
            "product_donor_frames": summary["product_donor_to_water_frames"],
        }
        table.append(row)
        near = [min(f["waters"], key=lambda w: w["O_C_A"]) for f in matched]
        times = np.arange(1, len(matched) + 1) * 0.05
        color = ("#0072B2", "#D55E00")[state == "removed"]
        for ax, field in zip(axes, ("O_C_A", "attack_angle_deg"), strict=True):
            ax.plot(
                times,
                [w[field] for w in near],
                color=color,
                linestyle="-" if i % 2 == 0 else "--",
                label=branch.replace("_", " "),
            )
    axes[0].axhline(3.5, color="black", linestyle=":", label="Attack distance limit")
    axes[1].axhspan(95, 125, color="grey", alpha=0.15, label="Attack angle gate")
    axes[0].set(ylabel="Nearest water O–C (Å)", ylim=(3.2, 6.5))
    axes[1].set(
        ylabel="Owater–C–Ocarbonyl (°)",
        xlabel="Production time after excluded equilibration (ps)",
        ylim=(40, 130),
    )
    axes[0].legend(fontsize=8, ncol=2)
    axes[1].legend(fontsize=8)
    fig.suptitle("No attack-compatible water appears in the matched first 5 ps")
    fig.savefig(ROOT / "matched_water_geometry.png", dpi=180)
    plt.close(fig)
    (ROOT / "assessment.json").write_text(json.dumps(report, indent=2) + "\n")
    with (ROOT / "matched_comparison.csv").open("w") as handle:
        writer = csv.DictWriter(handle, fieldnames=list(table[0]))
        writer.writeheader()
        writer.writerows(table)
    lines = [
        "# Four-replica hydration assessment",
        "",
        f"Native observation: {bundle['observed_utc']}.",
        "",
        "No promising attacking water yet. All four replicas have zero attack-only and zero joint attack/base frames in the matched first 5 ps production (100 saved frames each). Heating and 5 ps equilibration are excluded.",
        "",
        "| Replica | Parent/child water O | Minimum O–C Å | Same-frame angle ° | Same-frame Nα–O Å | Product N–O Å | Product NH→water frames |",
        "|---|---|---:|---:|---:|---:|---:|",
    ]
    for row in table:
        product = (
            f"{row['productN_Owater_A']:.2f}"
            if row["productN_Owater_A"] is not None
            else "absent"
        )
        lines.append(
            f"| {row['replica']} | {row['water_parent_O']}/{row['water_child_O']} | {row['min_OC_A']:.3f} | {row['same_frame_angle_deg']:.2f} | {row['Nalpha_Owater_A']:.2f} | {product} | {row['product_donor_frames']}/100 |"
        )
    lines += [
        "",
        "The same parent water O85435 is nearest for 100/100 frames in every replica; this identity recurrence is not a catalytic geometry. No reported water within 8 Å has a 95–125° attack angle in the matched interval, and none reaches O–C ≤3.5 Å. Product NH2 donation to this water occurs transiently, but water donation to product N, direct Nα/Asp base contacts, and the one-water Nα/product relay are absent. The product is acting as an occasional H-bond donor in these samples, not a demonstrated general base.",
        "",
        "All accepted production available at this frozen observation (5 ps retained seed01; 10 ps in the other three) likewise has zero attack-compatible waters. These unequal prefixes and preparation stages are reported separately in assessment.json; the removed-state equilibration minima are not production evidence. Product removal has not yet produced an attack-ready water. No preference between chemical states is statistically supported by these short samples.",
        "",
        "Native processes remain active in the four intended cores. Temperature, neutral effective charge, unchanged frozen exterior/box, acyl retention, Nα NH2/product NH2 and Asp proton inventories pass the existing accepted-stage gates. Every water remains MM; no hydrolysis, proton transfer, stationary-point or sampling-convergence claim follows. Exact same-frame base H distances/angles, repeated-water statistics, bond ranges, composition, native process evidence and source hashes are preserved in the JSON files.",
    ]
    (ROOT / "README.md").write_text("\n".join(lines) + "\n")
    manifest = {
        p.name: hashlib.sha256(p.read_bytes()).hexdigest()
        for p in ROOT.iterdir()
        if p.is_file() and p.name != "sha256.json"
    }
    (ROOT / "sha256.json").write_text(json.dumps(manifest, indent=2) + "\n")


if __name__ == "__main__":
    main()
