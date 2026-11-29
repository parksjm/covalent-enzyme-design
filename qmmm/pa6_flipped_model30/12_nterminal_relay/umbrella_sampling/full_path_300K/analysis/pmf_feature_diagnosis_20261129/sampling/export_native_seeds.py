"""Read-only native Geranium trajectory extraction for a fixed seed request."""

from __future__ import annotations

import csv
import hashlib
import itertools
import json
import logging
from pathlib import Path

import numpy as np
import parmed
from parmed import unit
from parmed.amber import Rst7
from parmed.amber.mask import AmberMask
from parmed.geometry import box_lengths_and_angles_to_vectors
from scipy.io import netcdf_file

BASE = Path(
    "/data/jpc/covalent-enzyme-design/qmmm/pa6_flipped_model30/"
    "12_nterminal_relay/umbrella_sampling/full_path_300K"
)
ALIAS = "/analysis/final_candidate_20261127/geranium_derived/"
ROLE = {
    "C": (19916, 6),
    "OG": (13916, 8),
    "HG": (13917, 1),
    "NT": (13905, 7),
    "NL": (19929, 7),
    "H1": (13906, 1),
    "H2": (13907, 1),
}


def digest(path: Path) -> str:
    """Return a streamed file SHA256."""
    h = hashlib.sha256()
    with path.open("rb") as stream:
        for chunk in iter(lambda: stream.read(1024 * 1024), b""):
            h.update(chunk)
    return h.hexdigest()


def measure(coords: np.ndarray, box: np.ndarray) -> tuple[np.ndarray, dict]:
    """Measure mapped triclinic physical CVs and all three Nterminal H distances."""
    if coords.shape != (104922, 3) or box.shape != (6,):
        raise ValueError("Unexpected coordinate/box dimensions")
    if not np.isfinite(coords).all() or not np.isfinite(box).all():
        raise ValueError("Nonfinite coordinate/box data")
    if np.any(box[:3] <= 0) or np.any((box[3:] <= 0) | (box[3:] >= 180)):
        raise ValueError("Invalid native periodic cell")
    vectors = box_lengths_and_angles_to_vectors(*box)
    cell = np.array(vectors.value_in_unit(unit.angstroms))
    neighbors = np.array(list(itertools.product((-1, 0, 1), repeat=3)))

    def distance(left: str, right: str) -> float:
        delta = coords[ROLE[left][0] - 1] - coords[ROLE[right][0] - 1]
        fractional = np.linalg.solve(cell.T, delta)
        images = (fractional - np.round(fractional) + neighbors) @ cell
        return float(np.linalg.norm(images, axis=1).min())

    co, cn = distance("C", "OG"), distance("C", "NL")
    oh, nh, lh = [distance(d, "HG") for d in ("OG", "NT", "NL")]
    contacts = dict(
        C_OG=co,
        C_N=cn,
        OG_HG=oh,
        NT_HG=nh,
        NL_HG=lh,
        NT_H1=distance("NT", "H1"),
        NT_H2=distance("NT", "H2"),
    )
    return np.array([cn - co, oh - nh, nh - lh]), contacts


def main(request: Path, output: Path) -> None:
    """Export fixed requested frames while preserving native source identity."""
    output.mkdir(parents=True, exist_ok=False)
    plan = json.loads(request.read_text())
    top_path = BASE / "inputs/system.prmtop"
    top_hash = digest(top_path)
    if top_hash != "448560852cfe65e86e6ef094f2bfc9551029dd1b3cf9847b17fb1a89116a8f63":
        raise ValueError("Topology does not match frozen approved topology")
    topology = parmed.load_file(str(top_path))
    if len(topology.atoms) != 104922:
        raise ValueError("Wrong native atom count")
    for atom_id, element in ROLE.values():
        if topology.atoms[atom_id - 1].atomic_number != element:
            raise ValueError("Mapped atom element mismatch")
    prepared = json.loads((BASE / "mixing_checks_20261127/prepared.json").read_text())
    active = np.array(
        AmberMask(topology, prepared["system"]["active_mask"]).Selection(), bool
    )
    if active.sum() != 4165:
        raise ValueError("Active shell differs from approved4165 atoms")
    reference_path = BASE / "inputs/seeds/01_activation_reverse_endpoint.ncrst"
    reference = Rst7.open(str(reference_path))
    reference_coords = reference.coordinates.reshape(-1, 3)
    rows, source_hashes = [], {}
    for item in plan["candidates"]:
        name = (
            f"bridge_{item['family']}_d_m{round(abs(item['center_qdel_A']) * 100):03d}"
        )
        csv_path = Path(item["source_csv"].replace(ALIAS, "/"))
        csv_hash = digest(csv_path)
        if csv_hash != item["source_csv_sha256"]:
            raise ValueError("Native CSV alias has different contents")
        traj_path = csv_path.parent / "trajectory.nc"
        if str(traj_path) not in source_hashes:
            source_hashes[str(traj_path)] = digest(traj_path)
        with csv_path.open(newline="") as stream:
            raw = list(csv.DictReader(stream))[item["trajectory_frame_1based"] - 1]
        frame = item["trajectory_frame_1based"] - 1
        with netcdf_file(traj_path, "r", mmap=False) as nc:
            coords = np.array(nc.variables["coordinates"][frame], dtype=float)
            box = np.r_[
                nc.variables["cell_lengths"][frame], nc.variables["cell_angles"][frame]
            ].astype(float)
            time = float(nc.variables["time"][frame])
        features, contacts = measure(coords, box)
        exterior_delta = float(
            np.abs(coords[~active] - reference_coords[~active]).max()
        )
        box_delta = float(np.abs(box - reference.box).max())
        if exterior_delta != 0 or box_delta != 0:
            raise ValueError(
                "Native frame fixed exterior/box differs; no silent restoration"
            )
        native_q = np.array([float(raw[k]) for k in ("q_acyl_A", "q_act_A", "q_del_A")])
        if (
            not np.allclose(features, native_q, atol=1e-6, rtol=0)
            or not np.allclose(features, item["actual_q_A"], atol=1e-6, rtol=0)
            or abs(time - float(raw["time_ps"])) > 1e-4
        ):
            raise ValueError("Frame/time/physical CV identity mismatch")
        for key in ("hg1_owner", "nalpha_h1_owner", "nalpha_h2_owner"):
            if int(raw[key]) != 13905:
                raise ValueError("Source proton inventory changed")
        if max(contacts[k] for k in ("NT_HG", "NT_H1", "NT_H2")) > 1.3:
            raise ValueError("Native Nterminal three-H contact inventory is invalid")
        target = output / f"{name}.ncrst"
        restart = Rst7(natom=104922, title=name, time=time)
        restart.coordinates, restart.box = coords, box
        restart.write(str(target), netcdf=True)
        reread = Rst7.open(str(target))
        if not np.array_equal(
            reread.coordinates.reshape(-1, 3), coords
        ) or not np.array_equal(reread.box, box):
            raise ValueError("Restart coordinate/box roundtrip changed payload")
        rows.append(
            dict(
                **item,
                name=name,
                remote_native_csv=str(csv_path),
                remote_native_trajectory=str(traj_path),
                time_ps=time,
                native_csv_sha256=csv_hash,
                atom_count=104922,
                actual_q_verified_A=features.tolist(),
                contacts_A=contacts,
                fixed_exterior_max_delta_A=exterior_delta,
                reference_box_max_delta=box_delta,
                coordinates_float64_sha256=hashlib.sha256(coords.tobytes()).hexdigest(),
                box_sha256=hashlib.sha256(box.tobytes()).hexdigest(),
                restart=str(target),
                restart_sha256=digest(target),
                velocities="absent; new first stage must create explicit fresh velocities",
            )
        )
        logging.info("Exported %s from %s:%d", name, traj_path, frame + 1)
    report = dict(
        request_sha256=digest(request),
        exporter_sha256=digest(Path(__file__)),
        topology_path=str(top_path),
        topology_sha256=top_hash,
        fixed_exterior_reference=str(reference_path),
        fixed_exterior_reference_sha256=digest(reference_path),
        active_atoms=int(active.sum()),
        source_trajectory_sha256=source_hashes,
        seeds=rows,
        acceptance=dict(
            native_sources_unchanged=True,
            full_atom_box_roundtrip=True,
            frames_times_CVs_validated=True,
            MD_launched=False,
        ),
    )
    (output / "export_manifest.json").write_text(
        json.dumps(report, indent=2, allow_nan=False) + "\n"
    )


if __name__ == "__main__":
    import argparse

    logging.basicConfig(level=logging.INFO)
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("request", type=Path)
    parser.add_argument("output", type=Path)
    args = parser.parse_args()
    main(args.request, args.output)
