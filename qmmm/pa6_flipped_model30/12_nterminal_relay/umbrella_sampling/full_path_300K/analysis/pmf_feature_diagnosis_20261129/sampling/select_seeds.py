"""Identify candidate saved frames within original and late mixing-check families."""

from __future__ import annotations

import json
import logging
from collections import defaultdict
from pathlib import Path

import numpy as np

from analyze import FROZEN, WORK, sha256, write


def main(
    centers: tuple[float, ...] = (-2.65, -2.35, -2.05, -1.75, -1.45, -1.15),
    output_name: str = "candidate_seed_frames.json",
) -> None:
    """Record nearest frame identity and mismatch without extracting or launching MD."""
    sources = json.loads((FROZEN / "sources.json").read_text())
    frozen = np.load(FROZEN / "weights.npz")
    a = np.load(FROZEN / "progress_ordered_diagnostics/distance_arrays.npz")
    q, counts = frozen["q"], frozen["counts"]
    offsets = np.r_[0, np.cumsum(counts)]
    proofs = defaultdict(list)
    for proof in sources["proofs"]:
        proofs[proof["state_id"]].append(proof)
    candidates = []
    for family in ("original", "late"):
        ids = [
            j
            for j, s in enumerate(sources["states"])
            if s["state_id"]
            in {f"geranium_mixing6/A026_{family}", f"geranium_mixing6/A028_{family}"}
        ]
        if len(ids) != 2:
            raise ValueError("Missing original/late seed lineage")
        index = np.concatenate([np.arange(offsets[j], offsets[j + 1]) for j in ids])
        keep = (
            (a["hg1_owner"][index] == 13905)
            & (a["nalpha_h1_owner"][index] == 13905)
            & (a["nalpha_h2_owner"][index] == 13905)
            & (a["r_nalpha_hg1"][index] < 1.3)
        )
        index = index[keep]
        if not len(index):
            raise ValueError("No matching tracked proton inventory")
        for center in centers:
            squared = (q[index, 0] + 0.5) ** 2 + (q[index, 2] - center) ** 2
            global_index = int(index[np.argmin(squared)])
            state_index = int(np.searchsorted(offsets, global_index, side="right") - 1)
            state = sources["states"][state_index]
            relative = global_index - offsets[state_index]
            raw_index = state["window_statistics"]["selected_indices"][relative]
            proof = proofs[state["state_id"]][raw_index // 100]
            source = next(k for k in proof["source_sha256"] if k.endswith(".csv"))
            trajectory = Path(source).parent / "trajectory.nc"
            candidates.append(
                dict(
                    family=family,
                    center_qacyl_A=-0.5,
                    center_qdel_A=center,
                    state_id=state["state_id"],
                    source_csv=source,
                    source_csv_sha256=proof["source_sha256"][source],
                    trajectory=str(trajectory),
                    trajectory_exists_locally=trajectory.exists(),
                    trajectory_frame_1based=int(raw_index % 100 + 1),
                    global_index=global_index,
                    actual_q_A=q[global_index].tolist(),
                    qdel_shift_A=float(center - q[global_index, 2]),
                    new_bias_kcal_mol=float(25 * squared.min()),
                    explicit_ramp_required=bool(abs(center - q[global_index, 2]) > 0.3),
                    verified_inventory=dict(HG1=13905, H1=13905, H2=13905),
                    coordinate_validation="Candidate only; native export must verify actual "
                    "trajectory frame, time, CV, atom map and coordinate hash before use",
                )
            )
    write(
        output_name,
        dict(
            candidates=candidates,
            source_sha256=sha256(WORK / "select_seeds.py"),
            metric="squared(qacyl+0.5)+squared(qdel-target); no cross-family seeds",
            native_bias_prefactor="25*dq^2 convention assumed; preflight must qualify",
            MD_launched=False,
        ),
    )
    logging.info("Recorded %d candidate seed frames", len(candidates))


if __name__ == "__main__":
    logging.basicConfig(level=logging.INFO)
    import argparse

    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--refined-eight-centers", action="store_true")
    args = parser.parse_args()
    if args.refined_eight_centers:
        main(
            (-2.65, -2.40, -2.15, -1.90, -1.65, -1.40, -1.15, -0.90),
            "candidate_seed_frames_refined.json",
        )
    else:
        main()
