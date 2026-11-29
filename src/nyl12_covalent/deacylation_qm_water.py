"""Prepare atom-preserving neutral-water expansions of the audited acylenzyme."""

from __future__ import annotations

from dataclasses import asdict
import json
from pathlib import Path
import shutil
from typing import Any

import numpy as np
from parmed.amber import AmberParm, Rst7
from parmed.amber.mask import AmberMask
from scipy.io import netcdf_file

from .ash272_qmmm import audit_qm_region, compact_mask
from .deacylation_hydration import digest
from .neb_umbrella_inputs import _block, _value, active_group_cards, audited_qmmm_block


def promote_water(
    topology: Any, qm_mask: str, active_mask: str, water_residue: int
) -> dict[str, Any]:
    """Audit promotion of an existing whole neutral water without changing atoms.

    Args:
        topology: Unmodified ParmEd topology.
        qm_mask: Existing explicit QM selection.
        active_mask: Existing movable selection.
        water_residue: One-based topology water residue number.

    Returns:
        Exact expanded mask, electron inventory and unchanged boundary evidence.
    """
    if not 1 <= water_residue <= len(topology.residues):
        raise ValueError("Water residue is outside topology")
    residue = topology.residues[water_residue - 1]
    atoms = list(residue.atoms)
    if residue.name not in {"WAT", "HOH", "TIP3"} or sorted(
        a.atomic_number for a in atoms
    ) != [1, 1, 8]:
        raise ValueError("Promotion requires one intact three-atom water")
    ids = {a.idx for a in atoms}
    if abs(sum(a.charge for a in atoms)) > 1e-6:
        raise ValueError("Water partial charges are not neutral")
    oxygen = next(a for a in atoms if a.atomic_number == 8)
    if {a.idx for a in oxygen.bond_partners} != ids - {oxygen.idx}:
        raise ValueError("Water oxygen must bond to its two hydrogens only")
    if any(a.idx not in ids for w in atoms for a in w.bond_partners):
        raise ValueError("Water has an external covalent bond")
    old = {i for i, yes in enumerate(AmberMask(topology, qm_mask).Selection()) if yes}
    active = {
        i for i, yes in enumerate(AmberMask(topology, active_mask).Selection()) if yes
    }
    if ids & old:
        raise ValueError("Water is already wholly or partially QM")
    if not old | ids <= active:
        raise ValueError("Expanded QM region must be wholly movable")

    def cuts(selection: set[int]) -> list[list[int]]:
        return sorted(
            sorted([b.atom1.idx + 1, b.atom2.idx + 1])
            for b in topology.bonds
            if (b.atom1.idx in selection) != (b.atom2.idx in selection)
        )

    before_cuts, after_cuts = cuts(old), cuts(old | ids)
    if before_cuts != after_cuts:
        raise ValueError("Neutral-water promotion changed QM/MM link cuts")
    before = audit_qm_region(
        topology,
        topology,
        sorted(old),
        {},
        reference_charge=-2,
        expected_link_h_count=len(before_cuts),
    )
    after = audit_qm_region(
        topology,
        topology,
        sorted(old | ids),
        {},
        reference_charge=-2,
        expected_link_h_count=len(after_cuts),
    )
    if after.electron_count - before.electron_count != 10:
        raise ValueError("Neutral H2O must add exactly ten QM electrons")
    return {
        "old": asdict(before),
        "new": asdict(after),
        "water_residue_1based": water_residue,
        "water_atom_ids_1based": sorted(i + 1 for i in ids),
        "water_oxygen_1based": oxygen.idx + 1,
        "qm_mask": compact_mask(sorted(i + 1 for i in old | ids)),
        "link_bonds_1based": before_cuts,
        "active_atom_count": len(active),
        "full_topology_partial_charge": float(sum(a.charge for a in topology.atoms)),
        "all_atom_count": len(topology.atoms),
        "all_hydrogen_count": sum(a.atomic_number == 1 for a in topology.atoms),
    }


def model_inputs(source: str, expanded_mask: str) -> tuple[str, str]:
    """Build a zero-step probe and finite-budget unconstrained optimization input.

    Args:
        source: Accepted 98-real-atom DFTB3/MM DL-FIND input.
        expanded_mask: Audited numeric atom selection after intact-water promotion.

    Returns:
        Native probe and proposed minimization input texts; neither is executed.
    """
    old_qmmm = audited_qmmm_block(source)
    old_mask = _value(old_qmmm, "qmmask")
    token = f"qmmask='{old_mask}'"
    if old_qmmm.count(token) != 1:
        raise ValueError("Unexpected QM mask token syntax")
    qmmm = old_qmmm.replace(token, f"qmmask='{expanded_mask}'")
    cntrl, dlfind = _block(source, "cntrl"), _block(source, "dlfind")
    required = {"imin": "1", "ntmin": "5", "maxcyc": "20000", "ntr": "0", "nmropt": "0"}
    if any(_value(cntrl, k) != v for k, v in required.items()):
        raise ValueError("Unexpected source optimization settings")
    if _value(dlfind, "optalg") != "LBFGS" or _value(dlfind, "maxcycle") != "20000":
        raise ValueError("Expected accepted finite LBFGS source")
    if "maxcyc=20000" not in cntrl or "maxcycle=20000" not in dlfind:
        raise ValueError("Unexpected optimizer budget token syntax")
    active = _value(dlfind, "active")
    proposed = (
        "Neutral QM water preorganization; UNLAUNCHED; not an attacking-water state\n"
        + cntrl.replace("maxcyc=20000", "maxcyc=40000")
        + "\n"
        + qmmm
        + "\n"
        + dlfind.replace("maxcycle=20000", "maxcycle=40000")
        + "\n"
    )
    probe = f"""Neutral QM water zero-step energy/gradient qualification; UNLAUNCHED
&cntrl
 imin=1, maxcyc=0, ntmin=1, ncyc=0,
 ntb=1, igb=0, ntc=1, ntf=1, cut=10.0, ifqnt=1, jfastw=4,
 ntr=0, nmropt=0, ibelly=1, bellymask='',
 ntpr=1, ntwr=1, ntxo=2,
/
{qmmm}
{active_group_cards(active)}"""
    return probe, proposed


def native_command(mdin: str) -> list[str]:
    """Return safe relative native filenames for an explicit model working directory.

    Args:
        mdin: Single input filename in the prepared model directory.

    Returns:
        Native Sander arguments excluding the executable.
    """
    names = [
        mdin,
        "system.prmtop",
        "model_frozen_source.ncrst",
        "probe.mdout",
        "probe.ncrst",
        "probe.mdinfo",
    ]
    if any(Path(n).name != n or not 0 < len(n.encode()) < 256 for n in names):
        raise ValueError(
            "Native filenames must be relative basenames shorter than256bytes"
        )
    return [
        "-O",
        "-i",
        names[0],
        "-p",
        names[1],
        "-c",
        names[2],
        "-o",
        names[3],
        "-r",
        names[4],
        "-inf",
        names[5],
    ]


def prepare(
    audit_path: Path,
    trajectory: Path,
    frame_1based: int,
    water_residue: int,
    output: Path,
) -> dict[str, Any]:
    """Prepare a new neutral-water model from a real saved trajectory frame.

    Args:
        audit_path: Existing accepted endpoint audit supplying original topology/settings.
        trajectory: Existing full-system native NetCDF trajectory.
        frame_1based: Explicit one-based native trajectory frame.
        water_residue: Existing neutral water to promote without moving atoms.
        output: New output directory; overwriting is prohibited.

    Returns:
        Atom/electron/boundary/provenance preparation record with native gates pending.
    """
    audit = json.loads(audit_path.read_text())
    top_path = Path(audit["files"]["source_topology"]["path"])
    mdin_path = Path(audit["files"]["endpoint_native_mdin"]["path"])
    for key, path in [
        ("source_topology", top_path),
        ("endpoint_native_mdin", mdin_path),
    ]:
        if digest(path) != audit["files"][key]["sha256"]:
            raise ValueError("Audited source identity changed")
    source = mdin_path.read_text()
    active_mask = _value(_block(source, "dlfind"), "active")
    old_mask = _value(audited_qmmm_block(source), "qmmask")
    topology = AmberParm(str(top_path))
    report = promote_water(topology, old_mask, active_mask, water_residue)
    if (
        report["old"]["real_atom_count"],
        report["new"]["real_atom_count"],
        len(report["link_bonds_1based"]),
        report["active_atom_count"],
        report["all_atom_count"],
    ) != (98, 101, 8, 4165, 104922):
        raise ValueError("Original audited model inventory changed")
    with netcdf_file(trajectory, "r", mmap=False) as nc:
        count = nc.variables["coordinates"].shape[0]
        if not 1 <= frame_1based <= count:
            raise ValueError("Native frame outside trajectory")
        index = frame_1based - 1
        xyz = np.array(nc.variables["coordinates"][index], dtype=float)
        box = np.concatenate(
            [nc.variables["cell_lengths"][index], nc.variables["cell_angles"][index]]
        )
        time = float(nc.variables["time"][index])
    if (
        xyz.shape != (len(topology.atoms), 3)
        or not np.isfinite(xyz).all()
        or not np.isfinite(box).all()
        or not np.isfinite(time)
    ):
        raise ValueError("Invalid native frame coordinates/time/box")
    bonds = {
        label: float(np.linalg.norm(xyz[a - 1] - xyz[b - 1]))
        for label, a, b in [
            ("Nalpha_H1", 13905, 13906),
            ("Nalpha_H2", 13905, 13907),
            ("Nleave_HG1", 19929, 13917),
            ("Nleave_HN", 19929, 19937),
        ]
    }
    if any(not 0.8 < value < 1.3 for value in bonds.values()):
        raise ValueError("Retained Nalpha NH2 / leaving amine HG1+HN inventory changed")
    probe, proposed = model_inputs(source, report["qm_mask"])
    command = native_command("probe.mdin")
    output.mkdir(parents=True, exist_ok=False)
    shutil.copyfile(top_path, output / "system.prmtop")
    restart = Rst7(natom=len(topology.atoms))
    restart.coordinates, restart.box, restart.time = xyz, box, time
    restart.write(str(output / "model_frozen_source.ncrst"), netcdf=True)
    written = Rst7.open(str(output / "model_frozen_source.ncrst"))
    if not np.array_equal(np.asarray(written.coordinates).reshape(-1, 3), xyz):
        raise ValueError("Extracted native-frame coordinate roundtrip changed values")
    (output / "probe.mdin").write_text(probe)
    (output / "proposed_minimize.mdin").write_text(proposed)
    (output / "source_minimize.mdin").write_text(source)
    (output / "endpoint_audit.json").write_text(audit_path.read_text())
    oxygen = report["water_oxygen_1based"] - 1
    vector = xyz[oxygen] - xyz[19916 - 1]
    carbonyl = xyz[19917 - 1] - xyz[19916 - 1]
    distance = float(np.linalg.norm(vector))
    angle = float(
        np.degrees(
            np.arccos(
                np.clip(
                    np.dot(vector, carbonyl)
                    / np.linalg.norm(vector)
                    / np.linalg.norm(carbonyl),
                    -1,
                    1,
                )
            )
        )
    )
    report.update(
        {
            "schema_version": 1,
            "status": "prepared_native_gate_pending",
            "scope": "Neutral-water preorganization only; no optimization, MD or reaction launched",
            "source_trajectory": str(trajectory.resolve()),
            "native_frame_1based": frame_1based,
            "time_ps": time,
            "source_coordinates": "Native float32 trajectory promoted losslessly to float64; new frozen baseline, not the former high-precision endpoint",
            "proton_distances_A": bonds,
            "water_C_A": distance,
            "water_C_O_angle_deg": angle,
            "near_attack_geometry": distance <= 3.5 and 95 <= angle <= 125,
            "frozen_source": "model_frozen_source.ncrst",
            "active_mask": active_mask,
            "native_probe_argv": [audit["files"]["sander"]["path"], *command],
            "native_gate": {
                "launched": False,
                "scc": None,
                "energy_finite": None,
                "full_force_finite": None,
                "reason": "Violet busy; no spare host qualified in this bounded preparation",
            },
            "energy_comparison": "101QM is a new Hamiltonian; do not splice98/101QM energies or PMFs",
            "sander": audit["files"]["sander"],
            "source_sha256": {
                str(p.resolve()): digest(p)
                for p in [audit_path, top_path, mdin_path, trajectory, Path(__file__)]
            },
            "prepared_sha256": {
                p.name: digest(p) for p in output.iterdir() if p.is_file()
            },
        }
    )
    (output / "preparation.json").write_text(json.dumps(report, indent=2) + "\n")
    return report
