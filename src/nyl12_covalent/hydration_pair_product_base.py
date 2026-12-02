"""Separate accepted-frame analysis including the retained product amine."""

from __future__ import annotations

from datetime import datetime, timezone
import hashlib
import json
from pathlib import Path
import subprocess
import sys
import time

import numpy as np
from parmed.amber import AmberParm, Rst7
from scipy.io import netcdf_file

from .hydration_pair_periodic import image_near


def _angle(a: np.ndarray, b: np.ndarray, c: np.ndarray) -> float:
    first, second = a - b, c - b
    return float(
        np.degrees(
            np.arccos(
                np.clip(
                    np.dot(first, second)
                    / (np.linalg.norm(first) * np.linalg.norm(second)),
                    -1,
                    1,
                )
            )
        )
    )


def contact(donor: np.ndarray, hydrogens: np.ndarray, acceptor: np.ndarray) -> dict:
    """Measure a donor-H-acceptor contact without inferring proton transfer."""
    values = [
        (float(np.linalg.norm(h - acceptor)), _angle(donor, h, acceptor))
        for h in hydrogens
    ]
    distance, angle = min(values)
    da = float(np.linalg.norm(donor - acceptor))
    return dict(
        donor_acceptor_A=da,
        hydrogen_acceptor_A=distance,
        donor_H_acceptor_deg=angle,
        accepted=da <= 3.5 and distance <= 2.5 and angle >= 140,
    )


def measure(xyz: np.ndarray, box: np.ndarray, audit: dict, waters: np.ndarray) -> dict:
    """Screen attack plus each possible base and two one-water relay directions."""
    site = audit["site"]

    def point(parent: int) -> np.ndarray:
        return xyz[site[str(parent)] - 1]

    carbon = point(19916)
    oxygen = image_near(xyz[waters[:, 0]], carbon, box)
    distances = np.linalg.norm(oxygen - carbon, axis=1)
    carbonyl = image_near(point(19917)[None, :], carbon, box)[0]
    bases = {"Nalpha": (13905,), "Asp272": (14559, 14560), "Asp274": (14578, 14579)}
    retained = audit["state"] == "retained"
    if retained:
        bases["product_amine"] = (19929,)
    rows = []
    for index in np.flatnonzero(distances <= 8):
        o = oxygen[index]
        h = o + xyz[waters[index, 1:]] - xyz[waters[index, 0]]
        attack = _angle(o, carbon, carbonyl)
        near = distances[index] <= 3.5 and 95 <= attack <= 125
        contacts = {}
        for label, parents in bases.items():
            entries = [
                contact(o, h, image_near(point(parent)[None, :], o, box)[0])
                for parent in parents
            ]
            contacts[label] = min(
                entries, key=lambda value: value["hydrogen_acceptor_A"]
            )
        relay = None
        if retained:
            na = image_near(point(13905)[None, :], o, box)[0]
            nh = image_near(np.array([point(13906), point(13907)]), na, box)
            pn = image_near(point(19929)[None, :], o, box)[0]
            ph = image_near(np.array([point(13917), point(19937)]), pn, box)
            na_to_water = contact(na, nh, o)
            product_to_water = contact(pn, ph, o)
            relay = dict(
                Nalpha_donor_to_water=na_to_water,
                product_donor_to_water=product_to_water,
                Nalpha_water_product_joint=na_to_water["accepted"]
                and contacts["product_amine"]["accepted"],
                product_water_Nalpha_joint=product_to_water["accepted"]
                and contacts["Nalpha"]["accepted"],
            )
        rows.append(
            dict(
                water_child_oxygen=int(waters[index, 0] + 1),
                O_C_A=float(distances[index]),
                attack_angle_deg=attack,
                near_attack=bool(near),
                water_donor_base=contacts,
                product_amine=contacts.get("product_amine"),
                one_water_relay=relay,
                joint_attack_base=[
                    key for key, value in contacts.items() if near and value["accepted"]
                ],
            )
        )
    return dict(
        nearest_water_O_C_A=float(distances.min()),
        reported_water_selection="Owater-Cacyl<=8A",
        product_amine_parent_atom=19929 if retained else None,
        waters=rows,
        joint_attack_base_candidates=[r for r in rows if r["joint_attack_base"]],
        all_waters_MM=True,
        proton_transfer_claimed=False,
    )


def _write(path: Path, value: dict) -> None:
    pending = path.with_suffix(".pending")
    pending.write_text(json.dumps(value, indent=2, allow_nan=False) + "\n")
    pending.replace(path)


def _journal(root: Path, phase: str, action: str, path: Path) -> None:
    subprocess.run(
        [
            sys.executable,
            str(root / "record_agent_action.py"),
            "--log",
            str(root / "actions.jsonl"),
            "--agent",
            "hydration_product_pair_product_base",
            "--phase",
            phase,
            "--action",
            action,
            "--file",
            str(path),
            "--permission-mode",
            "escalated",
            "--reason",
            "Lead requested retained productamine as alternative base at accepted block gates",
            "--rollback",
            "Read native outputs only; retain separate sidecar reports; no worker changes",
        ],
        check=True,
    )


def scan(root: Path) -> dict:
    """Analyze newly accepted stages once, retaining native input/output hashes."""
    sidecar = root / "product_base_sidecar"
    output = sidecar / "results"
    output.mkdir(exist_ok=True)
    processed, candidates = [], []
    for branch in sorted(root.glob("*_seed*")):
        cfg = json.loads((branch / "config.json").read_text())
        state = root / "states" / cfg["state"]
        audit = json.loads((state / "audit.json").read_text())
        stages = (
            "min",
            "canary",
            "heat",
            "equil",
            *(f"production_{i:02d}" for i in range(1, 6)),
        )
        new = [
            name
            for name in stages
            if (branch / name / "scientific_acceptance.json").exists()
            and not (output / f"{branch.name}_{name}.json").exists()
        ]
        if new:
            parm = AmberParm(str(state / "system.prmtop"))
            waters = np.array(
                [
                    [a.idx for a in res.atoms]
                    for res in parm.residues
                    if res.name == "WAT"
                ]
            )
        for name in new:
            folder = branch / name
            receipt = folder / "scientific_acceptance.json"
            _journal(
                root, "intent", f"Product-base analysis {branch.name}/{name}", receipt
            )
            records = []
            path = (
                folder / "restart.ncrst" if name == "min" else folder / "trajectory.nc"
            )
            if name == "min":
                rst = Rst7.open(str(path))
                records.append(
                    dict(
                        time_ps=0.0,
                        **measure(
                            np.asarray(rst.coordinates).reshape(-1, 3),
                            np.asarray(rst.box),
                            audit,
                            waters,
                        ),
                    )
                )
            else:
                with netcdf_file(path, "r", mmap=False) as nc:
                    for index in range(nc.variables["coordinates"].shape[0]):
                        xyz = np.asarray(
                            nc.variables["coordinates"][index], dtype=float
                        )
                        box = np.r_[
                            nc.variables["cell_lengths"][index],
                            nc.variables["cell_angles"][index],
                        ]
                        records.append(
                            dict(
                                time_ps=float(nc.variables["time"][index]),
                                **measure(xyz, box, audit, waters),
                            )
                        )
            found = [
                dict(frame=i, **record)
                for i, record in enumerate(records)
                if record["joint_attack_base_candidates"]
            ]
            result = dict(
                branch=branch.name,
                stage=name,
                frames=records,
                source_sha256={
                    str(p): hashlib.sha256(p.read_bytes()).hexdigest()
                    for p in (path, receipt, state / "audit.json")
                },
                candidates=found,
                hold_review_required=bool(found),
                sampling_converged=False,
            )
            target = output / f"{branch.name}_{name}.json"
            _write(target, result)
            _journal(
                root,
                "outcome",
                f"Product-base analysis {branch.name}/{name}; candidates={len(found)}",
                target,
            )
        for path in output.glob(f"{branch.name}_*.json"):
            result = json.loads(path.read_text())
            processed.append(
                dict(branch=branch.name, stage=result["stage"], report=str(path))
            )
            if result["hold_review_required"]:
                candidates.append(str(path))
    result = dict(
        observed_utc=datetime.now(timezone.utc).isoformat(),
        accepted_stage_reports=processed,
        candidate_review_reports=candidates,
        all_waters_MM=True,
        worker_mutations=False,
    )
    _write(sidecar / "native_state.json", result)
    return result


def watch(root: Path, hours: float = 48) -> None:
    """Inspect accepted-stage receipts every minute for a finite wall budget."""
    deadline = time.monotonic() + hours * 3600
    while time.monotonic() < deadline:
        result = scan(root)
        states = [
            json.loads(p.read_text())["status"]
            for p in root.glob("*_seed*/native_state.json")
        ]
        if result["candidate_review_reports"] or (
            len(states) == 4
            and all(s in {"failed", "completed", "candidate_hold"} for s in states)
        ):
            return
        time.sleep(60)
