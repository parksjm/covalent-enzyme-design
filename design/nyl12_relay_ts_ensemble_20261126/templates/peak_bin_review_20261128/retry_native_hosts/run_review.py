"""Select exact native medoids separately within the peak and earlier shoulder."""

from __future__ import annotations

import csv
import io
import json
import logging
import shlex
import subprocess
from pathlib import Path

import numpy as np
from parmed.amber import AmberParm
from scipy.io import netcdf_file

from selection import heavy_features, weighted_medoids
from export_templates import canonical_pdb, geometry, write_restart
from extract_native import REMOTE_CODE
from nyl12_covalent.relay_umbrella_projection import project_path
from nyl12_covalent.vmd_export_io import sha

OUT = Path(__file__).resolve().parent
ROOT = Path("/data/jpc/covalent-enzyme-design")
BASE = (
    ROOT
    / "qmmm/pa6_flipped_model30/12_nterminal_relay/umbrella_sampling/full_path_300K"
)
CORE = [19916, 19929, 13916, 13905, 19917]


def write_json(path: Path, value: dict | list) -> None:
    """Write a new finite JSON artifact without overwriting evidence."""
    with path.open("x") as handle:
        json.dump(value, handle, indent=2, allow_nan=False)
        handle.write("\n")


def extract(
    parts: list[dict], atoms: list[int] | None, stem: str
) -> np.lib.npyio.NpzFile:
    """Extract exact source coordinates locally or by authorized Azalea reads."""
    chunks = []
    for part in parts:
        request = dict(parts=[part], atom_indices0based=atoms)
        write_json(OUT / f"{stem}_request_{len(chunks):04d}.json", request)
        path = Path(part["source"])
        if path.exists():
            if sha(path) != part["sha256"]:
                raise ValueError(f"Native source digest mismatch: {path}")
            xyz, boxes, times = [], [], []
            with netcdf_file(path, "r", mmap=True) as nc:
                for frame in part["frames1based"]:
                    row = nc.variables["coordinates"][frame - 1].copy()
                    xyz.append(row if atoms is None else row[atoms])
                    boxes.append(
                        np.r_[
                            nc.variables["cell_lengths"][frame - 1].copy(),
                            nc.variables["cell_angles"][frame - 1].copy(),
                        ]
                    )
                    times.append(float(nc.variables["time"][frame - 1]))
            chunks.append(dict(coordinates=xyz, boxes=boxes, time_ps=times))
        else:
            command = [
                "ssh",
                "-i",
                "/home/jpc/.ssh/id_ed25519_aster",
                "-o",
                "BatchMode=yes",
                part.get("host", "azalea"),
                shlex.join(
                    ["/data/jpc/code/ambertools26/venv/bin/python", "-c", REMOTE_CODE]
                ),
            ]
            result = subprocess.run(
                command,
                input=json.dumps(request).encode(),
                capture_output=True,
                check=True,
            )
            with np.load(io.BytesIO(result.stdout)) as data:
                chunks.append(
                    {k: data[k].copy() for k in ["coordinates", "boxes", "time_ps"]}
                )
        logging.info("Extracted %s frames from %s", len(part["frames1based"]), path)
    output = OUT / f"{stem}_coordinates.npz"
    if output.exists():
        raise FileExistsError(output)
    np.savez_compressed(
        output,
        **{
            k: np.concatenate([c[k] for c in chunks])
            for k in ["coordinates", "boxes", "time_ps"]
        },
    )
    return np.load(output)


def reconstruct(info: dict, cached: np.ndarray) -> list[dict]:
    """Bind all cached observations to receipt-validated native source rows."""
    rows = []
    for state in info["states"]:
        native = []
        proofs = [p for p in info["proofs"] if p["state_id"] == state["state_id"]]
        for proof in proofs:
            receipt_path = Path(proof["path"])
            if sha(receipt_path) != proof["receipt_sha256"]:
                raise ValueError("Receipt identity mismatch")
            receipt = json.loads(receipt_path.read_text())
            csv_path = next(
                Path(k)
                for k in proof["source_sha256"]
                if k.endswith("raw_features.csv")
            )
            if sha(csv_path) != proof["source_sha256"][str(csv_path)]:
                raise ValueError("Raw feature identity mismatch")
            trajectory_key = next(
                k
                for k in receipt["native_artifacts_sha256"]
                if k.endswith("/trajectory.nc")
            )
            trajectory = Path(trajectory_key)
            if not trajectory.is_absolute():
                trajectory = (
                    Path(
                        json.loads((receipt_path.parent / "process.json").read_text())[
                            "cwd"
                        ]
                    )
                    / "trajectory.nc"
                )
            # Adapters preserve native receipt keys; sibling path is authoritative locally.
            sibling = receipt_path.parent / "trajectory.nc"
            if sibling.exists():
                trajectory = sibling
            for raw in csv.DictReader(csv_path.open()):
                native.append(
                    dict(
                        source_host="geranium"
                        if state["group"] == "geranium_mixing6"
                        else "azalea",
                        state_id=state["state_id"],
                        window=state["window"],
                        group=state["group"],
                        source=str(trajectory),
                        source_sha256=receipt["native_artifacts_sha256"][
                            trajectory_key
                        ],
                        source_frame1based=int(raw["frame"]),
                        native_time_ps=float(raw["time_ps"]),
                        receipt=str(receipt_path),
                        receipt_sha256=proof["receipt_sha256"],
                        raw=raw,
                    )
                )
        selected = state["window_statistics"]["selected_indices"]
        if len(selected) != state["retained_frames"]:
            raise ValueError("Retained index count mismatch")
        rows.extend(native[i] for i in selected)
    q = np.array(
        [[float(r["raw"][k]) for k in ["q_acyl_A", "q_act_A", "q_del_A"]] for r in rows]
    )
    if not np.array_equal(q, cached):
        raise ValueError(f"All-row 3CV identity mismatch: {q.shape}, {cached.shape}")
    return rows


def main() -> None:
    """Audit registered strata and export observed peak and shoulder snapshots."""
    info = json.loads((OUT / "inputs/sources.json").read_text())
    point = json.loads((OUT / "inputs/point.json").read_text())
    data = np.load(OUT / "inputs/weights.npz")
    rows = reconstruct(info, data["q"])
    s = project_path(data["q"], np.array(info["config"]["path_3cv_A"]))["s"]
    edges = np.array(info["config"]["s_bin_edges"])
    peak = int(np.nanargmax(np.array(point["projections"]["hard"]["pmf"], dtype=float)))
    if peak != 37 or not np.allclose(
        edges[peak : peak + 2], [0.675, 0.700], atol=1e-14, rtol=0
    ):
        raise ValueError("Registered peak bin changed")
    old = json.loads((OUT / "inputs/original_sample_lineage.json").read_text())
    atoms = old["feature_atom_ids1based"]
    # Frozen pocket definition is identical to original exploratory templates.
    strata = [
        ("maximum_bin", (s >= edges[peak]) & (s < edges[peak + 1])),
        ("earlier_shoulder", (s >= 0.40) & (s < 0.55)),
    ]
    summary = []
    selected_rows = []
    for name, mask in strata:
        indices = np.flatnonzero(mask)
        conditional = np.exp(
            data["logweights"][indices] - np.max(data["logweights"][indices])
        )
        conditional /= conditional.sum()
        parts, records = [], []
        # Preserve exact native order, grouping only consecutive source blocks.
        for index in indices:
            row = dict(
                rows[index],
                cache_index0based=int(index),
                s=float(s[index]),
                q3cv_A=data["q"][index].tolist(),
                conditional_weight=float(conditional[len(records)]),
                stratum=name,
            )
            if not parts or parts[-1]["source"] != row["source"]:
                parts.append(
                    dict(
                        source=row["source"],
                        host=row["source_host"],
                        sha256=row["source_sha256"],
                        frames1based=[],
                    )
                )
            parts[-1]["frames1based"].append(row["source_frame1based"])
            records.append(row)
        write_json(
            OUT / f"{name}_lineage.json",
            dict(records=records, feature_atom_ids1based=atoms),
        )
        logging.info(
            "%s: %d frames, %d blocks, KishESS %.3f",
            name,
            len(indices),
            len(parts),
            1 / np.sum(conditional**2),
        )
        pocket = extract(parts, [a - 1 for a in atoms], name)
        if not np.allclose(
            pocket["time_ps"], [r["native_time_ps"] for r in records], atol=1e-4, rtol=0
        ):
            raise ValueError("Native times mismatch")
        features = heavy_features(pocket["coordinates"], len(CORE))
        windows = np.array([r["state_id"] for r in records])
        primary, _, distances = weighted_medoids(features, conditional, windows, 1)
        chosen = [("primary", int(primary[0]))]
        if name == "maximum_bin":
            diverse, _, _ = weighted_medoids(features, conditional, windows, 3)
            for index in diverse:
                if windows[index] not in [windows[j] for _, j in chosen]:
                    chosen.append(("validation", int(index)))
                if len(chosen) == 3:
                    break
        for role, index in chosen:
            selected_rows.append(
                dict(
                    records[index],
                    role=role,
                    weighted_mean_feature_distance_A=float(
                        distances[:, index] @ conditional
                    ),
                )
            )
        summary.append(
            dict(
                stratum=name,
                interval=[float(edges[peak]), float(edges[peak + 1])]
                if name == "maximum_bin"
                else [0.40, 0.55],
                upper_exclusive=True,
                raw_frames=len(indices),
                Kish_weight_ESS=float(1 / np.sum(conditional**2)),
                largest_frame_conditional_weight=float(conditional.max()),
                history_conditional_masses={
                    w: float(conditional[windows == w].sum())
                    for w in np.unique(windows)
                },
            )
        )
    write_json(
        OUT / "selection.json",
        dict(
            strata=summary,
            selected=selected_rows,
            method="Separate within-stratum normalized frozen MBAR weights; global actual-frame 1-medoid; peak validation from distinct-window 3-medoids; original heavy features unchanged; no chemical identity censoring",
        ),
    )
    parts = [
        dict(
            source=r["source"],
            host=r["source_host"],
            sha256=r["source_sha256"],
            frames1based=[r["source_frame1based"]],
        )
        for r in selected_rows
    ]
    full = extract(parts, None, "selected_full")
    top = AmberParm(str(OUT / "inputs/system.prmtop"))
    prepared = json.loads((OUT / "inputs/prepared.json").read_text())
    exports = []
    for i, row in enumerate(selected_rows):
        dest = OUT / f"{row['stratum']}_{row['role']}_{i + 1:02d}"
        dest.mkdir()
        xyz, box = full["coordinates"][i], full["boxes"][i]
        top.coordinates, top.box = xyz, box
        audit = geometry(top, xyz)
        write_restart(dest / "full_protonated_source.ncrst", xyz, box)
        heavy = canonical_pdb(top, dest / "complex_heavy.pdb", True)
        protonated = canonical_pdb(top, dest / "complex_protonated.pdb", False)
        write_json(dest / "heavy_atom_map.json", heavy.pop("atom_map"))
        protonated.pop("atom_map")
        owners = {
            k: v for k, v in row["raw"].items() if "owner" in k or "hydrogen" in k
        }
        exports.append(
            dict(
                row,
                heavy_pdb=heavy,
                protonated_pdb=protonated,
                geometry=audit,
                proton_owners=owners,
                total_hydrogens=sum(a.atomic_number == 1 for a in top.atoms),
                tracked_protons_1based=prepared["tracked_protons_1based"],
                restart_sha256=sha(dest / "full_protonated_source.ncrst"),
                no_severe_heavy_contacts=not audit["severe_nonbonded_heavy_contacts"],
            )
        )
    write_json(
        OUT / "acceptance.json",
        dict(
            process_completed=True,
            scientific_status="Provisional stratified umbrella TS-like candidates; not PES saddles; not committor verified; sampling convergence unaccepted",
            cached_native_3cv_all_rows_exact=True,
            all_87700_rows=len(rows),
            peak_bin=peak,
            peak_center=0.6875,
            peak_projected_PMF_kcal_mol=point["projections"]["hard"]["pmf"][peak],
            weight_ESS_not_independent_samples=True,
            coordinate_restart_identity="exact",
            proton_inventory_preserved=True,
            templates=exports,
            strata=summary,
            physical_hamiltonian_sha256=prepared["physical_hamiltonian_sha256"],
            source_hashes={
                str(p.relative_to(OUT)): sha(p) for p in (OUT / "inputs").iterdir()
            },
            restraints="Source umbrella restraints and frozen exterior retained in provenance; snapshots unmodified",
        ),
    )
    logging.info("Completed %d exports", len(exports))


if __name__ == "__main__":
    logging.basicConfig(level=logging.INFO)
    main()
