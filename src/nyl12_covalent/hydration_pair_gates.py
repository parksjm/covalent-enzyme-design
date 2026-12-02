"""Native electronic, boundary, force and joint-water gates for paired hydration."""

from __future__ import annotations

from pathlib import Path
import re
from typing import Any

import numpy as np
from parmed.amber import Rst7
from scipy.io import netcdf_file

from .dftb_scc_validation import audit_dftb_scc
from .hydration_pair_periodic import image_near

NUMBER = r"[-+]?\d*\.?\d+(?:[eEdD][-+]?\d+)?"


def native_electronic(text: str, links: int) -> dict:
    """Require explicit native neutralization, unchanged charge and verified SCC."""
    scc = audit_dftb_scc(text)
    totals = re.findall(r"Sum of MM \+ QM region is now\s*=\s*(" + NUMBER + ")", text)
    if (
        not scc["verified_scc_history"]
        or scc["recovered_trial_count"]
        or "Forcing neutrality..." not in text
        or not totals
        or any(abs(float(value)) > 0.001 for value in totals)
        or not re.search(r"qmcharge\s*=\s*-2\b", text)
        or not re.search(rf"nlink\s*=\s*{links}\b", text)
        or re.search(r"\b(?:NaN|Infinity)\b|FATAL|ERROR:|SHAKE cannot", text, re.I)
    ):
        raise ValueError("Native SCC/charge/link/numeric gate failed")
    return dict(scc=scc, effective_total_e=float(totals[-1]), forcing_neutrality=True)


def minimization_energy(text: str) -> tuple[float, float, float]:
    """Read the final native minimization energy, RMS force and maximum force."""
    rows = re.findall(
        rf"^\s*\d+\s+({NUMBER})\s+({NUMBER})\s+({NUMBER})\s+\S+\s+\d+\s*$", text, re.M
    )
    if not rows:
        raise ValueError("Missing native energy/force row")
    result = tuple(float(value.replace("D", "E")) for value in rows[-1])
    if not np.isfinite(result).all():
        raise ValueError("Nonfinite native energy or forces")
    return result


def coordinates_gate(
    xyz: np.ndarray,
    baseline: np.ndarray,
    active: np.ndarray,
    box: np.ndarray,
    expected_box: np.ndarray,
    tolerance: float = 1e-6,
) -> dict:
    """Check finite coordinates, the exact static exterior and periodic box."""
    if (
        xyz.shape != baseline.shape
        or not np.isfinite(xyz).all()
        or box.shape != (6,)
        or not np.allclose(box, expected_box, atol=1e-5, rtol=0)
    ):
        raise ValueError("Nonfinite/invalid coordinates or changed box")
    delta = float(np.abs(xyz[~active] - baseline[~active]).max())
    if delta > tolerance:
        raise ValueError("Frozen exterior changed")
    return dict(frozen_max_displacement_A=delta, box_unchanged=True)


def _angle(first: np.ndarray, vertex: np.ndarray, last: np.ndarray) -> np.ndarray:
    a, b = first - vertex, last - vertex
    denominator = np.linalg.norm(a, axis=-1) * np.linalg.norm(b, axis=-1)
    if (denominator == 0).any():
        raise ValueError("Zero-length geometric vector")
    return np.degrees(np.arccos(np.clip(np.sum(a * b, axis=-1) / denominator, -1, 1)))


def frame_geometry(
    xyz: np.ndarray,
    box: np.ndarray,
    audit: dict,
    waters: np.ndarray,
    hydrogen_ids: np.ndarray,
    qm_heavy_ids: np.ndarray,
    heavy_ids: np.ndarray,
) -> dict:
    """Check acyl/proton chemistry and identify simultaneous attack/base contacts."""
    site = audit["site"]

    def point(parent: int) -> np.ndarray:
        return xyz[site[str(parent)] - 1]

    def image(values: np.ndarray, origin: np.ndarray) -> np.ndarray:
        single = values.ndim == 1
        points = values.reshape(-1, 3)
        result = image_near(points, origin, box)
        return result[0] if single else result

    lengths = {
        "acyl_C_OG1_A": np.linalg.norm(point(19916) - point(13916)),
        "carbonyl_C_O_A": np.linalg.norm(point(19916) - point(19917)),
        "Nalpha_H1_A": np.linalg.norm(point(13905) - point(13906)),
        "Nalpha_H2_A": np.linalg.norm(point(13905) - point(13907)),
    }
    ranges = ((1.1, 1.8), (1.05, 1.5), (0.8, 1.3), (0.8, 1.3))
    if not all(
        low < value < high
        for value, (low, high) in zip(lengths.values(), ranges, strict=True)
    ):
        raise ValueError(f"Acyl or Nalpha proton inventory changed: {lengths}")
    if audit["state"] == "retained":
        for hydrogen in (13917, 19937):
            if not 0.8 < np.linalg.norm(point(19929) - point(hydrogen)) < 1.3:
                raise ValueError("Product NH2 proton inventory changed")
        if np.linalg.norm(point(19916) - point(19929)) < 2:
            raise ValueError("Scissile amide reformed")
    base = np.array([point(i) for i in (13905, 14559, 14560, 14578, 14579)])
    for oxygen in base[1:]:
        if (
            np.linalg.norm(image(xyz[hydrogen_ids], oxygen) - oxygen, axis=1).min()
            < 1.25
        ):
            raise ValueError("Asp272/274 protonation changed")
    # All waters stay MM and intact; geometry is descriptive, not a reaction claim.
    oxygen = xyz[waters[:, 0]]
    hydrogens = oxygen[:, None, :] + (xyz[waters[:, 1:]] - oxygen[:, None, :])
    oh = np.linalg.norm(hydrogens - oxygen[:, None, :], axis=2)
    if not ((oh > 0.65) & (oh < 1.4)).all():
        raise ValueError("MM water covalent geometry failed")
    carbon = point(19916)
    oxygen = image(oxygen, carbon)
    distance = np.linalg.norm(oxygen - carbon, axis=1)
    attack_angle = _angle(oxygen, carbon, image(point(19917), carbon))
    selected = np.flatnonzero(
        (distance <= 3.5) & (attack_angle >= 95) & (attack_angle <= 125)
    )
    candidates = []
    for index in selected:
        o = oxygen[index]
        hs = image(xyz[waters[index, 1:]], o)
        acceptors = image(base, o)
        for which, a in enumerate(acceptors):
            for h in hs:
                if (
                    np.linalg.norm(o - a) <= 3.5
                    and np.linalg.norm(h - a) <= 2.5
                    and float(_angle(o, h, a)) >= 140
                ):
                    candidates.append(
                        dict(
                            water_child_oxygen=int(waters[index, 0] + 1),
                            O_C_A=float(distance[index]),
                            attack_angle_deg=float(attack_angle[index]),
                            base_parent_atom=(13905, 14559, 14560, 14578, 14579)[which],
                        )
                    )
    minimum = np.inf
    for atom in qm_heavy_ids:
        delta = image(xyz[heavy_ids], xyz[atom]) - xyz[atom]
        distances = np.linalg.norm(delta, axis=1)
        minimum = min(minimum, float(distances[heavy_ids != atom].min()))
    if minimum < 0.75:
        raise ValueError("Severe heavy-atom clash at QM region")
    return dict(
        chemistry={key: float(value) for key, value in lengths.items()},
        nearest_water_O_C_A=float(distance.min()),
        minimum_QM_heavy_contact_A=minimum,
        joint_candidates=candidates,
    )


def validate_stage(
    folder: Path,
    initial: Path,
    audit: dict,
    active: np.ndarray,
    parm: Any,
    stage: str,
    config: dict,
) -> dict:
    """Apply independent scientific gates to an already completed native stage."""
    text = (folder / "run.mdout").read_text()
    electronic = native_electronic(text, len(audit["partition"]["links"]))
    source, restart = Rst7.open(str(initial)), Rst7.open(str(folder / "restart.ncrst"))
    base = np.asarray(source.coordinates).reshape(-1, 3)
    xyz = np.asarray(restart.coordinates).reshape(-1, 3)
    box = np.asarray(source.box)
    boundary = coordinates_gate(xyz, base, active, np.asarray(restart.box), box)
    waters = np.array(
        [[a.idx for a in res.atoms] for res in parm.residues if res.name == "WAT"],
        dtype=int,
    )
    if waters.shape[1] != 3:
        raise ValueError("Native TIP3P atom inventory changed")
    hydrogen_ids = np.array([a.idx for a in parm.atoms if a.atomic_number == 1])
    heavy_ids = np.array([a.idx for a in parm.atoms if a.atomic_number > 1])
    from parmed.amber.mask import AmberMask

    qm = AmberMask(parm, audit["qmmask"]).Selection()
    qm_heavy = np.array(
        [a.idx for a in parm.atoms if qm[a.idx] and a.atomic_number > 1]
    )
    metrics = frame_geometry(xyz, box, audit, waters, hydrogen_ids, qm_heavy, heavy_ids)
    frames = []
    if stage == "min":
        energy, rms, gmax = minimization_energy(text)
        if (
            rms > config["minimization_rms_limit_kcal_mol_A"]
            or gmax > config["force_max_kcal_mol_A"]
        ):
            raise ValueError("Preparation force gate failed")
        metrics.update(
            energy_kcal_mol=energy,
            rms_force=rms,
            max_force=gmax,
            stationary_point_convergence_claimed=False,
        )
    else:
        rows = re.findall(
            r"NSTEP\s*=\s*(\d+)\s+TIME\(PS\)\s*=\s*(\S+)\s+TEMP\(K\)\s*=\s*(\S+)",
            text.split("A V E R A G E S", 1)[0],
        )
        expected = {"canary": 100, "heat": 2000, "equil": 10000, "production": 10000}[
            stage
        ]
        energies = re.findall(r"EPtot\s*=\s*(\S+)", text)
        if not rows or int(rows[-1][0]) != expected or not energies:
            raise ValueError("Incomplete native MD steps")
        values = [float(value) for row in rows for value in row[1:]] + [
            float(v) for v in energies
        ]
        velocities = np.asarray(restart.vels)
        if (
            not np.isfinite(values).all()
            or not np.isfinite(velocities).all()
            or velocities.size != xyz.size
        ):
            raise ValueError("Nonfinite native MD state")
        lower = 150 if stage == "heat" else 250
        if not lower <= float(rows[-1][2]) <= 350:
            raise ValueError("MD temperature outside declared range")
        with netcdf_file(folder / "forces.nc", "r", mmap=False) as nc:
            forces = np.asarray(nc.variables["forces"][:])
            force_max = float(np.linalg.norm(forces, axis=-1).max())
        if not np.isfinite(forces).all() or force_max > config["force_max_kcal_mol_A"]:
            raise ValueError("MD native force gate failed")
        with netcdf_file(folder / "trajectory.nc", "r", mmap=False) as nc:
            coordinates = nc.variables["coordinates"]
            for index in range(coordinates.shape[0]):
                frame = np.array(coordinates[index], dtype=float)
                lengths = np.array(nc.variables["cell_lengths"][index])
                angles = np.array(nc.variables["cell_angles"][index])
                # Native trajectories are float32; restarts are checked at 1e-6 A.
                coordinates_gate(frame, base, active, np.r_[lengths, angles], box, 1e-5)
                measured = frame_geometry(
                    frame, box, audit, waters, hydrogen_ids, qm_heavy, heavy_ids
                )
                frames.append(
                    dict(
                        frame=index,
                        time_ps=float(nc.variables["time"][index]),
                        **measured,
                    )
                )
        metrics.update(completed_steps=expected, force_max_kcal_mol_A=force_max)
    return dict(
        electronic=electronic,
        boundary=boundary,
        endpoint=metrics,
        frames=frames,
        candidate_hold=bool(
            metrics["joint_candidates"] or any(f["joint_candidates"] for f in frames)
        ),
        process_accepted=True,
        chemical_retention_accepted=True,
        sampling_converged=False,
    )
