"""Export canonical mature-chain templates with unaltered physical coordinates."""

from __future__ import annotations

import csv
import json
import logging
from collections import Counter
from pathlib import Path
from typing import Any

import numpy as np
from parmed.amber import AmberParm, NetCDFRestart
from parmed.formats import PDBFile
from scipy.spatial import cKDTree

from prepare_templates import BASE, CORE, FIXED, OUT, WEIGHTS, write_json

from nyl12_covalent.es_seed_display import _display
from nyl12_covalent.vmd_chain_groups import display_chain_groups
from nyl12_covalent.vmd_export_io import sha


def write_restart(path: Path, xyz: np.ndarray, box: np.ndarray) -> None:
    """Write and exactly reread a full protonated physical NetCDF restart.

    Args:
        path: New output path.
        xyz: Native physical coordinates, excluding virtual caps.
        box: Native cell lengths and angles.
    """
    if path.exists():
        raise FileExistsError(path)
    handle = NetCDFRestart.open_new(str(path), len(xyz), True, False, title=path.stem)
    try:
        handle.coordinates, handle.box = xyz, box
    finally:
        handle.close()
    verify = NetCDFRestart.open_old(str(path))
    try:
        if not np.array_equal(xyz, np.asarray(verify.coordinates).reshape(-1, 3)):
            raise ValueError("Source/restart coordinate identity failed")
        if not np.array_equal(box, np.asarray(verify.box).reshape(-1)):
            raise ValueError("Source/restart periodic-cell identity failed")
    finally:
        verify.close()


def canonical_pdb(top: Any, path: Path, heavy: bool) -> dict:
    """Export eight mature chains plus one separate four-residue PA6.

    Args:
        top: Physical Amber topology with source coordinates assigned.
        path: New canonical PDB path.
        heavy: Omit hydrogen atoms for LigandMPNN if true.

    Returns:
        Explicit atom map and independent roundtrip acceptance evidence.
    """
    if path.exists():
        raise FileExistsError(path)
    kept = [
        a.idx
        for a in top.atoms
        if a.residue.idx < 1316 and (not heavy or a.atomic_number > 1)
    ]
    if [r.name for r in top.residues[1312:1316]] != ["P6N", "P6I", "P6I", "P6C"]:
        raise ValueError("Expected the mapped single PA6L4 substrate")
    mask = np.zeros(len(top.atoms), dtype=int)
    mask[kept] = 1
    model = top[mask.tolist()]
    model.coordinates = top.coordinates[kept]
    records = []
    for r in model.residues:
        original = r.idx + 1
        chain, number = (
            _display(original, {}) if original <= 1312 else ("I", original - 1312)
        )
        r.chain, r.number = chain, number
        r.ter = original in [232, 464, 696, 928, 1024, 1120, 1216, 1312, 1316]
    for i, (atom, original) in enumerate(zip(model.atoms, kept, strict=True)):
        atom.number = i + 1
        records.append(
            dict(
                serial=i + 1,
                original_atom_id1based=original + 1,
                chain=atom.residue.chain,
                canonical_residue=atom.residue.number,
                atom_name=atom.name,
                atomic_number=atom.atomic_number,
            )
        )
    PDBFile.write(model, str(path), renumber=False, standard_resnames=True)
    parsed = PDBFile.parse(str(path))
    if len(parsed.atoms) != len(kept) or len(parsed.residues) != 1316:
        raise ValueError("PDB atom/residue inventory changed")
    error = float(np.max(np.abs(parsed.coordinates - top.coordinates[kept])))
    if error > 0.000501:
        raise ValueError("PDB precision exceeds expected0.001Angstrom rounding")
    chain_counts = Counter(r.chain for r in parsed.residues)
    expected = {c: 232 if c in "ABCD" else 96 for c in "ABCDEFGH"} | {"I": 4}
    if chain_counts != expected:
        raise ValueError("Canonical mature-chain residue counts failed")
    for chain in "EFGH":
        start = next(r for r in parsed.residues if r.chain == chain)
        if start.number != 233 or start.name != "THR":
            raise ValueError("Mature beta N-terminalThr233 mapping failed")
    lines = path.read_text().splitlines()
    if any(line.startswith("ATOM  ") and line[21] == "I" for line in lines):
        raise ValueError("Substrate requires separate HETATM records")
    return dict(
        path=str(path),
        sha256=sha(path),
        atoms=len(kept),
        residues=1316,
        chain_residue_counts=dict(chain_counts),
        ter_records=sum(x.startswith("TER") for x in lines),
        max_coordinate_roundtrip_error_A=error,
        atom_map=records,
    )


def geometry(top: Any, xyz: np.ndarray) -> dict:
    """Audit reactive bonds and severe nonbonded heavy contacts."""
    pairs = dict(
        C_N=[19916, 19929],
        C_OG1=[19916, 13916],
        C_O=[19916, 19917],
        OG1_HG1=[13916, 13917],
        Nalpha_HG1=[13905, 13917],
        Nleave_HG1=[19929, 13917],
        Nalpha_H1=[13905, 13906],
        Nalpha_H2=[13905, 13907],
        Nleave_H1=[19929, 13906],
        Nleave_H2=[19929, 13907],
        OG1_H1=[13916, 13906],
        OG1_H2=[13916, 13907],
    )
    distances = {
        name: float(np.linalg.norm(xyz[a - 1] - xyz[b - 1]))
        for name, (a, b) in pairs.items()
    }
    heavy = [a.idx for a in top.atoms if a.atomic_number > 1 and a.residue.idx < 1316]
    clashes = []
    for i, j in cKDTree(xyz[heavy]).query_pairs(1.8):
        a, b = top.atoms[heavy[i]], top.atoms[heavy[j]]
        if b in a.bond_partners or any(b in n.bond_partners for n in a.bond_partners):
            continue
        if {a.idx + 1, b.idx + 1} == {13916, 19916}:
            continue
        clashes.append(
            dict(
                atom_ids1based=[a.idx + 1, b.idx + 1],
                distance_A=float(np.linalg.norm(xyz[a.idx] - xyz[b.idx])),
            )
        )
    return dict(
        bond_distances_A=distances,
        severe_nonbonded_heavy_cutoff_A=1.8,
        excluded_contacts="Native1-2/1-3 pairs and formingOG1-carbonylC bond",
        severe_nonbonded_heavy_contacts=clashes,
        finite_coordinates=bool(np.isfinite(xyz).all()),
    )


def main() -> None:
    """Export selected native snapshots and their complete source manifest."""
    selection = json.loads((OUT / "selection.json").read_text())
    lineage = json.loads((OUT / "sample_lineage.json").read_text())
    frames = np.load(OUT / "full_frame_coordinates.npz")
    top = AmberParm(str(BASE / "inputs/system.prmtop"))
    display_chain_groups(top, {a.idx + 1: a.idx for a in top.atoms})
    prepared = json.loads((BASE / "prepared.json").read_text())
    report = json.loads((FIXED / "fixed_30ps_analysis.json").read_text())
    templates = []
    for i, row in enumerate(selection["selected"]):
        name = (
            f"medoid_{i + 1:02d}_{row['window']}_frame_{row['source_frame1based']:03d}"
        )
        dest = OUT / name
        dest.mkdir(exist_ok=False)
        xyz, box = frames["coordinates"][i], frames["boxes"][i]
        top.coordinates, top.box = xyz, box
        write_restart(dest / "full_protonated_source.ncrst", xyz, box)
        heavy = canonical_pdb(top, dest / "complex_heavy.pdb", True)
        protonated = canonical_pdb(top, dest / "complex_protonated.pdb", False)
        write_json(dest / "heavy_atom_map.json", heavy.pop("atom_map"))
        protonated.pop("atom_map")
        with (
            BASE / row["window"] / row["stage"] / "raw_features.csv"
        ).open() as handle:
            raw = list(csv.DictReader(handle))[row["source_frame1based"] - 1]
        if (
            int(raw["frame"]) != row["source_frame1based"]
            or abs(float(raw["time_ps"]) - (row["production_time_ps"] + 6)) > 1e-4
        ):
            raise ValueError("Raw CSV source-frame identity mismatch")
        native_q = [float(raw[k]) for k in ["q_acyl_A", "q_act_A", "q_del_A"]]
        if not np.allclose(native_q, row["q3cv_A"], rtol=0, atol=1e-12):
            raise ValueError("Cached/native raw3CV mismatch")
        statistics = next(
            r for r in report["window_selection"] if r["window"] == row["window"]
        )
        audit = geometry(top, xyz)
        if audit["severe_nonbonded_heavy_contacts"]:
            raise ValueError(f"Severe heavyatomclashes in selectedframe: {audit}")
        templates.append(
            dict(
                row,
                name=name,
                heavy_pdb=heavy,
                protonated_pdb=protonated,
                restart=dict(
                    path=str(dest / "full_protonated_source.ncrst"),
                    sha256=sha(dest / "full_protonated_source.ncrst"),
                    physical_atoms=len(xyz),
                    source_coordinate_identity="exact",
                    includes_velocities=False,
                ),
                physical_time_ps=float(frames["time_ps"][i]),
                geometry=audit,
                proton_owners={
                    k: raw[k]
                    for k in [
                        "hg1_owner",
                        "nalpha_h1_owner",
                        "nalpha_h2_owner",
                        "hydrogen_owners",
                        "ambiguous_hydrogens_within_1_30_A",
                    ]
                },
                native_proton_inventory=dict(
                    total_hydrogens=sum(a.atomic_number == 1 for a in top.atoms),
                    tracked_protons_1based=prepared["tracked_protons_1based"],
                ),
                window_g_by_column=statistics["g_by_column"],
                diagnostic_columns=report["diagnostic_columns"],
            )
        )
    roles = prepared["atom_ids_1based"] | {
        "carbonyl_O": 19917,
        "Nalpha_H1": 13906,
        "Nalpha_H2": 13907,
    }
    role_map = {
        name: dict(
            original_atom_id1based=aid,
            original_index0based=aid - 1,
            canonical_chain=_display(top.atoms[aid - 1].residue.idx + 1, {})[0]
            if top.atoms[aid - 1].residue.idx < 1312
            else "I",
            canonical_residue=_display(top.atoms[aid - 1].residue.idx + 1, {})[1]
            if top.atoms[aid - 1].residue.idx < 1312
            else top.atoms[aid - 1].residue.idx + 1 - 1312,
            atom_name=top.atoms[aid - 1].name,
        )
        for name, aid in roles.items()
    }
    manifest = dict(
        schema_version=1,
        campaign="Exploratory relay barrier-region ensemble",
        scientific_status="Umbrella-sampled medoids; not committor-verified transition states; sampling convergence unaccepted",
        selection=selection,
        templates=templates,
        provenance=lineage["source_hashes"],
        reactive_roles=role_map,
        physical_hamiltonian_sha256=prepared["physical_hamiltonian_sha256"],
        physics=prepared["system"],
        proton_policy=prepared["proton_policy"],
        temperature_K=300,
        restraints="Originaltwo-CV harmonicumbrella;4165movable atoms; original frozenexterior",
        burn_in="Fixed5ps discarded ONCE percontinuousproductionwindow; retained5.05through30.00ps; no refit",
        correlation="Distinct sourcewindows; existinggdiagnostics retained; no independence/convergence claim",
        mapping="A-Dalpha1-232; E-Hbeta233-328; A/E B/F C/G D/H maturepairs; I singlePA6L4res1-4; activeA/E; no232-to233peptide or clonedsubstrates",
        features=dict(
            core_atom_ids1based=CORE,
            pocket_atom_ids1based=lineage["feature_atom_ids1based"][len(CORE) :],
            hydrogens_used=False,
        ),
        source_hashes={
            str(p): sha(p)
            for p in [
                OUT / "prepare_templates.py",
                OUT / "extract_native.py",
                OUT / "selection.py",
                OUT / "export_templates.py",
                OUT / "full_frame_coordinates.npz",
                OUT / "pocket_coordinates.npz",
                WEIGHTS,
                BASE / "inputs/system.prmtop",
                BASE / "prepared.json",
            ]
        },
    )
    write_json(OUT / "template_manifest.json", manifest)
    logging.info(
        "Exported3canonical templates; heavycounts=%s",
        [r["heavy_pdb"]["atoms"] for r in templates],
    )


if __name__ == "__main__":
    logging.basicConfig(level=logging.INFO)
    main()
