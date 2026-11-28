"""Diagnose excluded first-five-ps boundary starts without reweighting."""

from __future__ import annotations
import csv
import json
from collections import Counter
from pathlib import Path
import numpy as np
from nyl12_covalent.reaction_distance_stats import extract_row, sha256

WORK = Path(__file__).resolve().parent
BASE = WORK.parent.parent
TARGET = np.array([-2.0017626443723335, -0.8137761722753188, -2.3827318583904473])
KEYS = ("q_acyl_A", "q_act_A", "q_del_A")


def main() -> None:
    """Preserve raw initialization differences and influential-neighborhood visits."""
    output = []
    hashes = {}
    for folder in sorted(
        (BASE / "activation_support_boundary_20261128").glob("activation_boundary*")
    ):
        stage = folder / "03_production_5ps"
        receipt = stage / "analysis_acceptance.json"
        record = json.loads(receipt.read_text())
        electronic = record["electronic_history"]
        if (
            not record["accepted"]
            or not electronic["passed"]
            or not electronic["verified_scc_history"]
            or electronic["fatal_markers"]
            or electronic["unresolved_trials"]
        ):
            raise ValueError("Native acceptance or SCC history invalid")
        path = stage / "raw_features.csv"
        if sha256(path) != record["csv_sha256"]:
            raise ValueError("CSV source hash mismatch")
        for name, key in (("process.json", "process_sha256"),):
            if sha256(stage / name) != record[key]:
                raise ValueError("Process provenance mismatch")
        hashes[str(receipt)] = sha256(receipt)
        hashes[str(path)] = sha256(path)
        with path.open() as handle:
            rows = list(csv.DictReader(handle))
        if len(rows) != 100:
            raise ValueError("Expected exactly first 100 production frames")
        direct = [extract_row(row) for row in rows]
        q = np.array([[float(row[key]) for key in KEYS] for row in rows])
        near = np.all(abs(q - TARGET) <= 0.15, axis=1)
        item = {
            "window": folder.name,
            "n_excluded_frames": 100,
            "near_target_frames": int(near.sum()),
            "hg1_owner_fractions": {
                str(k): v / 100
                for k, v in Counter(r["hg1_owner"] for r in direct).items()
            },
            "q_statistics_A": {
                key: {
                    "mean": float(q[:, i].mean()),
                    "std_population": float(q[:, i].std()),
                    "min": float(q[:, i].min()),
                    "p10_p50_p90": np.percentile(q[:, i], [10, 50, 90]).tolist(),
                    "max": float(q[:, i].max()),
                }
                for i, key in enumerate(KEYS)
            },
            "SCC_passed": True,
            "csv_hash_verified": True,
            "three_direct_CV_identities_verified": True,
        }
        output.append(item)
    paired = []
    for center in ("01", "02", "03"):
        pair = [r for r in output if f"_{center}_" in r["window"]]
        original = next(r for r in pair if "original_es" in r["window"])
        dominant = next(r for r in pair if "dominant_es" in r["window"])
        paired.append(
            {
                "center": center,
                "dominant_minus_original_mean_q_A": {
                    key: dominant["q_statistics_A"][key]["mean"]
                    - original["q_statistics_A"][key]["mean"]
                    for key in KEYS
                },
            }
        )
    old = WORK.parent / "review_20261128_01/checkpoint_001_main70ps_supplement43"
    data = np.load(old / "weights.npz")
    sources = json.loads((old / "sources.json").read_text())
    mask = np.all(abs(data["q"] - TARGET) <= 0.15, axis=1)
    indices = np.repeat(np.arange(100), data["counts"])
    result = {
        "scope": "Unweighted first 5 ps production initialization diagnostic. All 600 frames remain excluded from PMF under unchanged once-only 5 ps discard. Not equilibrium probability, independent sampling or convergence evidence.",
        "target_q_A": TARGET.tolist(),
        "box_half_width_each_q_A": 0.15,
        "new600_near_target_frames": sum(r["near_target_frames"] for r in output),
        "new_histories_visiting_target": sum(
            r["near_target_frames"] > 0 for r in output
        ),
        "new_centers_visiting_target": len(
            {r["window"].split("_")[2] for r in output if r["near_target_frames"]}
        ),
        "old82000_near_target_frames": int(mask.sum()),
        "old_histories_visiting_target": [
            sources["states"][i]["state_id"] for i in np.unique(indices[mask])
        ],
        "histories": output,
        "paired_starts": paired,
        "source_sha256": hashes,
    }
    (WORK / "boundary_first5ps_diagnostic.json").write_text(
        json.dumps(result, indent=2, allow_nan=False) + "\n"
    )
    table = []
    for row in output:
        table.append(
            {
                "window": row["window"],
                "near_target_frames": row["near_target_frames"],
                **{key + "_mean": row["q_statistics_A"][key]["mean"] for key in KEYS},
                "hg1_owner_fractions": json.dumps(
                    row["hg1_owner_fractions"], sort_keys=True
                ),
            }
        )
    with (WORK / "boundary_first5ps_table.csv").open("w") as handle:
        writer = csv.DictWriter(handle, fieldnames=list(table[0]))
        writer.writeheader()
        writer.writerows(table)


if __name__ == "__main__":
    main()
