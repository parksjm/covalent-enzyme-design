"""Reproduce physical binding metrics and native parity without changing movies."""

from __future__ import annotations
import csv
import hashlib
import json
import logging
import struct
from pathlib import Path
import numpy as np
from parmed.amber import AmberParm
from scipy.io import netcdf_file
from scipy.spatial import cKDTree
from nyl12_covalent.active_site_geometry import angle_degrees, projected_herschlag_phi
from nyl12_covalent.vmd_export_io import record

WORK = Path(__file__).resolve().parent
CAMPAIGN = WORK.parents[2]
BUNDLE = (
    CAMPAIGN
    / "vmd_progress/verified_relay_main100_supplement30_controls10_20261129_evening"
)
ROLES = {
    "carbon": 19916,
    "oxygen": 19917,
    "leaving_n": 19929,
    "og1": 13916,
    "hg1": 13917,
    "thr_n": 13905,
    "phe_n": 1638,
    "asn_nd2": 2732,
    "adjacent_c": 19915,
}


def sha(path: Path) -> str:
    """Return a streaming digest of the retained source."""
    with path.open("rb") as handle:
        return hashlib.file_digest(handle, "sha256").hexdigest()


def main() -> None:
    """Stream every movie frame and compare the first three exact raw sources."""
    manifest = json.loads((BUNDLE / "manifest.json").read_text())
    mapping = json.loads((BUNDLE / "qm_indices.json").read_text())
    ids = sorted(
        mapping["original_to_stripped_index_0based"],
        key=lambda a: mapping["original_to_stripped_index_0based"][a],
    )
    kept = np.array(ids, int) - 1
    mp = {int(a): i for i, a in enumerate(ids)}
    parm = AmberParm(str(CAMPAIGN / "inputs/system.prmtop"))
    labels = {}
    for role, old in ROLES.items():
        atom = parm.atoms[old - 1]
        labels[role] = dict(
            original_atom1based=old,
            stripped_index0based=mp[old],
            name=atom.name,
            residue=atom.residue.name,
            residue1based=atom.residue.idx + 1,
        )
    ligand = [a for a in parm.atoms if a.residue.name.startswith("P6")]
    ligand_ids = {a.idx for a in ligand}
    amides = []
    for atom in ligand:
        if atom.atomic_number != 6:
            continue
        oxygen = [a for a in atom.bond_partners if a.atomic_number == 8]
        nitrogen = [a for a in atom.bond_partners if a.atomic_number == 7]
        if oxygen and nitrogen:
            amides.append(
                dict(
                    carbon=atom.idx + 1,
                    oxygen=oxygen[0].idx + 1,
                    nitrogen=nitrogen[0].idx + 1,
                )
            )
    ligand_heavy = [mp[a.idx + 1] for a in ligand if a.atomic_number > 1]
    protein_heavy = [
        mp[a.idx + 1]
        for a in parm.atoms
        if a.idx + 1 in mp
        and a.idx not in ligand_ids
        and a.atomic_number > 1
        and a.residue.idx < 1312
    ]
    acceptors = [
        mp[a.idx + 1]
        for a in parm.atoms
        if a.idx + 1 in mp and a.atomic_number in (7, 8)
    ]
    bgp_path = (
        CAMPAIGN / "analysis/latest_refresh_20261129_1800/reactive_support/frames.npz"
    )
    with np.load(bgp_path) as cached:
        logging.info("Support cache keys: %s", cached.files)
        bgp = cached["s"].copy()
    frames, parity = [], []
    with (BUNDLE / "path.dcd").open("rb") as stream:
        controls = struct.unpack("<20i", record(stream)[4:])
        record(stream)
        atoms = struct.unpack("<i", record(stream))[0]
        if atoms != len(kept) or controls[0] != len(manifest["frame_plan"]):
            raise ValueError("Header/mapping mismatch")
        for j, source in enumerate(manifest["frame_plan"]):
            record(stream)
            xyz = np.stack(
                [np.frombuffer(record(stream), dtype="<f4") for _ in range(3)], axis=1
            ).astype(float)
            a = {role: xyz[mp[old]] for role, old in ROLES.items()}

            def distance(left: str, right: str) -> float:
                return float(np.linalg.norm(a[left] - a[right]))

            row = {
                k: source[k]
                for k in (
                    "state_id",
                    "source",
                    "source_frame1based",
                    "production_time_ps",
                    "frozen_PMF_dataset_row0based",
                )
            }
            row.update(
                frame0based=j,
                hard_s=source["actual_projected_s"],
                bgp_s=float(bgp[source["frozen_PMF_dataset_row0based"]]),
                og1_c_A=distance("og1", "carbon"),
                oxygen_phe_n_A=distance("oxygen", "phe_n"),
                oxygen_asn_nd2_A=distance("oxygen", "asn_nd2"),
                bd_deg=angle_degrees(a["og1"], a["carbon"], a["oxygen"]),
                phi_deg=projected_herschlag_phi(
                    a["og1"], a["oxygen"], a["carbon"], a["leaving_n"], a["adjacent_c"]
                ),
                hg1_og1_A=distance("hg1", "og1"),
                hg1_thr_n_A=distance("hg1", "thr_n"),
            )
            nearest = min(
                amides, key=lambda b: np.linalg.norm(xyz[mp[b["carbon"]]] - a["og1"])
            )
            row["nearest_amide_carbon1based"] = nearest["carbon"]
            row["nearest_amide_og1_c_A"] = float(
                np.linalg.norm(xyz[mp[nearest["carbon"]]] - a["og1"])
            )
            nearest_owner = acceptors[
                int(np.argmin(np.linalg.norm(xyz[acceptors] - a["hg1"], axis=1)))
            ]
            row["hg1_nearest_NO_original1based"] = int(kept[nearest_owner] + 1)
            tree = cKDTree(xyz[protein_heavy])
            contacts = tree.query_ball_point(xyz[ligand_heavy], 4.0)
            row["substrate_heavy_atoms_contact4A"] = sum(bool(v) for v in contacts)
            row["substrate_protein_heavy_pairs4A"] = sum(map(len, contacts))
            if j < 3:
                raw_path = Path(source["source"])
                with netcdf_file(raw_path, "r", mmap=False) as nc:
                    native = np.asarray(
                        nc.variables["coordinates"][source["source_frame1based"] - 1],
                        float,
                    )
                error = native[kept] - xyz
                if np.max(np.abs(error)) != 0:
                    raise ValueError("Native/source coordinate mismatch")
                parity.append(
                    dict(
                        frame0based=j,
                        source_sha256=sha(raw_path),
                        all_atom_max_error_A=float(np.max(np.abs(error))),
                        all_atom_rms_component_A=float(np.sqrt(np.mean(error**2))),
                        qm_max_error_A=float(
                            np.max(
                                np.abs(
                                    error[mapping["stripped_qm_atom_indices_0based"]]
                                )
                            )
                        ),
                        metrics=row.copy(),
                    )
                )
            frames.append(row)
        if stream.read(1):
            raise ValueError("Trailing DCD bytes")
    with (WORK / "movie_metrics.csv").open("w") as handle:
        writer = csv.DictWriter(handle, fieldnames=list(frames[0]))
        writer.writeheader()
        writer.writerows(frames)

    def statistics(rows: list[dict]) -> dict:
        return dict(
            n=len(rows),
            phi_negative=sum(r["phi_deg"] < 0 for r in rows),
            both_oxy_distances_over4A=sum(
                r["oxygen_phe_n_A"] > 4 and r["oxygen_asn_nd2_A"] > 4 for r in rows
            ),
            wrong_nearest_amide=sum(
                r["nearest_amide_carbon1based"] != ROLES["carbon"] for r in rows
            ),
            ranges={
                k: [min(r[k] for r in rows), max(r[k] for r in rows)]
                for k in (
                    "og1_c_A",
                    "oxygen_phe_n_A",
                    "oxygen_asn_nd2_A",
                    "bd_deg",
                    "phi_deg",
                    "bgp_s",
                )
            },
        )

    result = dict(
        frames=len(frames),
        labels=labels,
        amides=amides,
        first3_exact_native_parity=parity,
        first50=statistics(frames[:50]),
        all_movie=statistics(frames),
        hard_s_below0=sum(r["hard_s"] < 0 for r in frames),
        bgp_backward_steps=int(np.sum(np.diff([r["bgp_s"] for r in frames]) < 0)),
        caveat="Downsampled biased histories: counts are movie descriptions, not equilibrium populations. Euclidean native pocket distances and contacts; no wrapping or alignment applied.",
        inputs={
            str(p): sha(p)
            for p in [
                BUNDLE / "manifest.json",
                BUNDLE / "qm_indices.json",
                BUNDLE / "path.parm7",
                BUNDLE / "path.dcd",
                bgp_path,
                Path(__file__),
            ]
        },
    )
    (WORK / "diagnosis.json").write_text(json.dumps(result, indent=2) + "\n")
    logging.info("First frame %s", frames[0])
    logging.info("All movie %s; first50 %s", result["all_movie"], result["first50"])


if __name__ == "__main__":
    logging.basicConfig(level=logging.INFO, format="%(levelname)s %(message)s")
    main()
