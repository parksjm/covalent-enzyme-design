"""Prepare source-indexed, actual-frame regional medoids for exploratory design."""

from __future__ import annotations

import json
import logging
from pathlib import Path

import numpy as np
from parmed.amber import AmberParm
from parmed.formats import PDBFile
from scipy.spatial.distance import cdist

from extract_native import extract
from selection import heavy_features, weighted_medoids

from nyl12_covalent.vmd_chain_groups import display_chain_groups
from nyl12_covalent.vmd_export_io import sha

ROOT = Path(__file__).resolve().parents[3]
OUT = Path(__file__).resolve().parent
BASE = (
    ROOT
    / "qmmm/pa6_flipped_model30/12_nterminal_relay/umbrella_sampling/full_path_300K"
)
FIXED = BASE / "analysis/fixed_burnin_20261126"
WEIGHTS = (
    FIXED / "endpoint_diagnostics_20261126/weighted_bin_sensitivity_20261126"
    "/retry_with_historical_feature_mapping/matched_weights.npz"
)
CORE = [19916, 19929, 13916, 13905, 19917]


def write_json(path: Path, data: dict | list) -> None:
    """Write a derived JSON artifact without replacing prior evidence."""
    if path.exists():
        raise FileExistsError(path)
    path.write_text(json.dumps(data, indent=2, allow_nan=False) + "\n")


def plan() -> None:
    """Bind strict regional samples to native receipt/source frames and heavy atoms."""
    report = json.loads((FIXED / "fixed_30ps_analysis.json").read_text())
    request_path = Path(report["checkpoint"]) / "analysis_request.json"
    request = json.loads(request_path.read_text())
    cached = np.load(WEIGHTS)
    indices = np.flatnonzero((cached["s"] >= 0.65) & (cached["s"] <= 0.75))
    top = AmberParm(str(BASE / "inputs/system.prmtop"))
    display_chain_groups(top, {a.idx + 1: a.idx for a in top.atoms})
    movie = BASE / "vmd_progress/current"
    manifest = json.loads((movie / "manifest.json").read_text())
    reference = PDBFile.parse(str(movie / "coordinate_probe_first.pdb"))
    mapping = {int(a): i for i, a in enumerate(manifest["original_atom_ids_1based"])}
    heavy = [
        a.idx + 1 for a in top.atoms if a.atomic_number > 1 and a.residue.idx < 1316
    ]
    positions = reference.coordinates[[mapping[a] for a in heavy]]
    core_xyz = reference.coordinates[[mapping[a] for a in CORE]]
    pocket = [
        a
        for a, d in zip(heavy, cdist(positions, core_xyz).min(axis=1), strict=True)
        if d <= 6.0 and a not in CORE
    ]
    atom_ids = CORE + pocket
    parts, records = [], []
    for wi in np.unique(cached["window_index"][indices]):
        label = request["windows"][int(wi)]["label"]
        selected = indices[cached["window_index"][indices] == wi]
        for block in range(4, 9):
            stage = f"{block:02d}_production_5ps"
            take = [
                int(i)
                for i in selected
                if int(round(cached["production_time_ps"][i] / 0.05) - 1) // 100 + 3
                == block
            ]
            if not take:
                continue
            parent = BASE / label / stage
            receipt = json.loads((parent / "analysis_acceptance.json").read_text())
            source = parent / "trajectory.nc"
            source_hash = receipt["native_artifacts_sha256"][
                str(source.relative_to(BASE))
            ]
            frames = []
            for i in take:
                frame = (
                    int(round(cached["production_time_ps"][i] / 0.05)) - 1
                ) % 100 + 1
                frames.append(frame)
                records.append(
                    dict(
                        cache_index0based=i,
                        window=label,
                        stage=stage,
                        source=str(source),
                        source_sha256=source_hash,
                        source_frame1based=frame,
                        production_time_ps=float(cached["production_time_ps"][i]),
                        s=float(cached["s"][i]),
                        weight=float(cached["weights"][i]),
                        q3cv_A=cached["q3cv_A"][i].tolist(),
                        receipt_sha256=sha(parent / "analysis_acceptance.json"),
                    )
                )
            parts.append(
                dict(source=str(source), sha256=source_hash, frames1based=frames)
            )
    if sorted(r["cache_index0based"] for r in records) != indices.tolist():
        raise ValueError("Retained source-frame mapping is incomplete")
    write_json(
        OUT / "pocket_request.json",
        dict(parts=parts, atom_indices0based=[a - 1 for a in atom_ids]),
    )
    write_json(
        OUT / "sample_lineage.json",
        dict(
            records=records,
            feature_atom_ids1based=atom_ids,
            core_atom_ids1based=CORE,
            source_hashes={
                str(p): sha(p)
                for p in [
                    WEIGHTS,
                    FIXED / "fixed_30ps_analysis.json",
                    request_path,
                    BASE / "inputs/system.prmtop",
                    movie / "manifest.json",
                    movie / "coordinate_probe_first.pdb",
                ]
            },
        ),
    )


def select() -> None:
    """Select three observed distinct-window medoids using every regional frame."""
    lineage = json.loads((OUT / "sample_lineage.json").read_text())
    samples = lineage["records"]
    pocket = np.load(OUT / "pocket_coordinates.npz")
    times = np.array([r["production_time_ps"] + 6 for r in samples])
    if not np.allclose(pocket["time_ps"], times, rtol=0, atol=1e-4):
        raise ValueError(
            "Native trajectory times disagree with retained-sample provenance"
        )
    weights = np.array([r["weight"] for r in samples])
    conditional = weights / weights.sum()
    features = heavy_features(pocket["coordinates"], len(CORE))
    chosen, groups, distances = weighted_medoids(
        features, weights, np.array([r["window"] for r in samples])
    )
    selected = []
    for group, index in enumerate(chosen):
        member = groups == group
        selected.append(
            dict(
                samples[index],
                medoid_group=group,
                conditional_frame_weight=float(conditional[index]),
                represented_conditional_mass=float(conditional[member].sum()),
                represented_raw_frames=int(member.sum()),
                weighted_mean_distance_A=float(
                    np.average(distances[member, index], weights=weights[member])
                ),
            )
        )
    write_json(
        OUT / "selection.json",
        dict(
            selected=selected,
            regional_frames=len(samples),
            regional_global_mass=float(weights.sum()),
            conditional_ESS=float(1 / (conditional**2).sum()),
            max_conditional_frame_weight=float(conditional.max()),
            features="5core heavy pair distances and6A initial pocket-heavy-to-core distances; each group divided by sqrt dimension",
            algorithm="Greedy weighted3medoids then within-cluster actual-medoid refinement; distinct source windows",
            source_hashes={
                str(p): sha(p)
                for p in [
                    OUT / "selection.py",
                    OUT / "sample_lineage.json",
                    OUT / "pocket_coordinates.npz",
                ]
            },
        ),
    )
    np.savez_compressed(
        OUT / "regional_assignments.npz",
        cache_index0based=[r["cache_index0based"] for r in samples],
        conditional_weights=conditional,
        medoid_group=groups,
        selected_rows=chosen,
        heavy_features_A=features,
    )
    parts = [
        dict(
            source=r["source"],
            sha256=r["source_sha256"],
            frames1based=[r["source_frame1based"]],
        )
        for r in selected
    ]
    write_json(
        OUT / "full_frame_request.json", dict(parts=parts, atom_indices0based=None)
    )
    logging.info(
        "Selected %s",
        [(r["window"], r["source_frame1based"], r["s"]) for r in selected],
    )


def main() -> None:
    """Execute one explicit phase; never refit MBAR or alter native inputs."""
    import argparse

    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("phase", choices=["plan", "pocket", "select", "full"])
    args = parser.parse_args()
    if args.phase == "plan":
        plan()
    elif args.phase == "select":
        select()
    else:
        stem = "pocket" if args.phase == "pocket" else "full_frame"
        extract(
            json.loads((OUT / f"{stem}_request.json").read_text()),
            OUT / f"{stem}_coordinates.npz",
        )


if __name__ == "__main__":
    logging.basicConfig(level=logging.INFO)
    main()
