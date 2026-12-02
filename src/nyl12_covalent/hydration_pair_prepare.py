"""Prepare immutable, mapped inputs for four matched hydration diagnostics."""

from __future__ import annotations

from datetime import datetime, timezone
import json
from pathlib import Path
import shutil
from typing import Any

import numpy as np
from parmed.amber import AmberParm, Rst7
from parmed.amber.mask import AmberMask

from .deacylation_hydration import digest, write_json
from .hydration_pair_periodic import image_near
from .hydration_pair_seeds import stage_seeds
from .hydration_pair_contracts import (
    PRODUCT,
    SEEDS,
    atom_map,
    atom_mask,
    charge_ledger,
    native_input,
    partition,
)


def farthest_sodium(parm: Any, xyz: np.ndarray, box: np.ndarray) -> dict:
    """Select the sodium farthest from any solute atom under minimum imaging."""
    solute = xyz[
        [a.idx for a in parm.atoms if a.residue.name not in {"WAT", "Na+", "Cl-"}]
    ]
    distances = []
    for atom in parm.atoms:
        if atom.residue.name == "Na+":
            delta = image_near(solute, xyz[atom.idx], box) - xyz[atom.idx]
            distances.append((float(np.linalg.norm(delta, axis=1).min()), atom.idx + 1))
    if not distances:
        raise ValueError("No explicit sodium available")
    distance, identity = max(distances)
    if distance < 15:
        raise ValueError("No sufficiently distant sodium")
    return dict(
        parent_atom=identity,
        nearest_solute_distance_A=distance,
        selection="maximum minimum-image distance to any parent solute atom",
    )


def prepare(repo: Path, destination: Path) -> None:
    """Freeze the approved 101 ps source, two states and paired seed replicas.

    Args:
        repo: Existing project checkout containing the accepted parent.
        destination: New attempt directory; existing directories are refused.
    """
    parent = (
        repo / "qmmm/pa6_flipped_model30/13_deacylation_pilot/hydration_reconnaissance"
    )
    cfg = json.loads((parent / "config.json").read_text())
    gate = json.loads((parent / "extend_19/scientific_acceptance.json").read_text())
    status = json.loads((parent / "extend_19/status.json").read_text())
    restart = parent / "extend_19/restart.ncrst"
    topology = parent / "inputs/system.prmtop"
    if (
        not gate["acyl_retained"]
        or not gate["scc_verified"]
        or not gate["boundary"]["box_unchanged"]
        or gate["boundary"]["frozen_max_displacement_A"] != 0
        or digest(restart) != status["restart_sha256"]
        or digest(topology) != cfg["input_sha256"]["inputs/system.prmtop"]
    ):
        raise ValueError("Parent identity or acceptance changed")
    native = Rst7.open(str(restart))
    xyz = np.array(native.coordinates).reshape(-1, 3)
    box = np.array(native.box)
    original = AmberParm(str(topology))
    qm = np.array(AmberMask(original, cfg["qmmask"]).Selection(), dtype=bool)
    active = np.array(AmberMask(original, cfg["active_mask"]).Selection(), dtype=bool)
    parent_partition = partition(original, qm, (98, 8, 368))
    if not all(active[i - 1] for i in PRODUCT) or len(PRODUCT) != 40:
        raise ValueError("Product membership or mobility changed")
    product_qm = [a for a in original.atoms if a.idx + 1 in PRODUCT and qm[a.idx]]
    if sorted(a.atomic_number for a in product_qm) != [1] * 6 + [6] * 2 + [7]:
        raise ValueError("Neutral C2H7N capped product QM inventory changed")
    ion = farthest_sodium(original, xyz, box)
    destination.mkdir(parents=True, exist_ok=False)
    inputs = destination / "parent"
    inputs.mkdir()
    for path in (
        restart,
        topology,
        parent / "inputs/source.mdin",
        parent / "extend_19/scientific_acceptance.json",
        parent / "extend_19/status.json",
    ):
        shutil.copy2(path, inputs / path.name)
    source = (inputs / "source.mdin").read_text()
    state_records = {}
    for state in ("retained", "removed"):
        output = destination / "states" / state
        output.mkdir(parents=True)
        parm = AmberParm(str(topology))
        parm.coordinates, parm.box = xyz, box
        deleted = set() if state == "retained" else set(PRODUCT) | {ion["parent_atom"]}
        mapping = atom_map(len(parm.atoms), deleted)
        if state == "removed":
            parm.atoms[13916 - 1].charge += 0.407
            parm.strip(atom_mask(sorted(deleted)))
        mapped_qm = np.zeros(len(parm.atoms), dtype=bool)
        mapped_active = mapped_qm.copy()
        for before, after in mapping.items():
            mapped_qm[after - 1] = qm[before - 1]
            mapped_active[after - 1] = active[before - 1]
        evidence = partition(
            parm, mapped_qm, (98, 8, 368) if state == "retained" else (89, 7, 342)
        )
        ledger = charge_ledger(
            np.array([a.charge for a in parm.atoms]), mapped_qm, evidence["links"]
        )
        ledger.pop("embedding_charges")
        parm.save(str(output / "system.prmtop"), overwrite=False)
        initial = Rst7(
            natom=len(parm.atoms),
            title="Accepted101ps mapped coordinates; no inserted waters",
            time=0,
        )
        initial.coordinates, initial.box = parm.coordinates, box
        initial.write(str(output / "initial.ncrst"), netcdf=True)
        np.save(output / "active.npy", mapped_active)
        mapped = {str(before): after for before, after in mapping.items()}
        write_json(
            output / "atom_map.json",
            dict(
                parent_to_child=mapped,
                child_to_parent={
                    str(after): before for before, after in mapping.items()
                },
                deleted_parent_atoms=sorted(deleted),
            ),
        )
        record = dict(
            state=state,
            atoms=len(parm.atoms),
            active_atoms=int(mapped_active.sum()),
            partition=evidence,
            charge_ledger=ledger,
            removed_sodium=ion if deleted else None,
            carrier_ledger_transfer={"parent_atom": 13916, "delta_e": 0.407}
            if deleted
            else None,
            site={
                str(i): mapping.get(i)
                for i in (
                    13905,
                    13906,
                    13907,
                    13916,
                    13917,
                    14559,
                    14560,
                    14578,
                    14579,
                    19916,
                    19917,
                    19929,
                    19937,
                )
            },
            qmmask=atom_mask(list(np.flatnonzero(mapped_qm) + 1)),
            active_mask=atom_mask(list(np.flatnonzero(mapped_active) + 1)),
        )
        write_json(output / "audit.json", record)
        if deleted:
            parm.atoms[mapping[13916] - 1].charge -= 0.407
            parm.atoms[mapping[13905] - 1].charge += 0.407
            alt = charge_ledger(
                np.array([a.charge for a in parm.atoms]), mapped_qm, evidence["links"]
            )
            if (
                abs(
                    alt["adjust_q2_shift_per_mm_atom_e"]
                    - ledger["adjust_q2_shift_per_mm_atom_e"]
                )
                > 1e-14
            ):
                raise ValueError("Carrier ledger relocation changed embedding")
            parm.save(str(output / "alternate_ledger.prmtop"), overwrite=False)
        for seed, core in zip(
            SEEDS, (12, 13) if state == "retained" else (14, 15), strict=True
        ):
            branch = destination / f"{state}_seed{SEEDS.index(seed) + 1:02d}"
            branch.mkdir()
            streams = stage_seeds(SEEDS.index(seed) + 1)
            input_names = {name: f"{name}.mdin" for name in ("min", *streams)}
            input_names.update(spe_primary="spe.mdin", spe_alternate="spe.mdin")
            write_json(
                branch / "config.json",
                dict(
                    state=state,
                    seed=seed,
                    physical_core=core,
                    preparation_mode="fresh",
                    stage_seeds=streams,
                    stage_input_files=input_names,
                    max_wall_hours=48,
                    production_ps=25,
                    excluded_equilibration_ps=5,
                    force_max_kcal_mol_A=500,
                    minimization_rms_limit_kcal_mol_A=100,
                    candidate_gate="attack O-C<=3.5A angle95-125; samewater donor to Nalpha/Asp272/Asp274 O-A<=3.5A H-A<=2.5A O-H-A>=140deg",
                ),
            )
            for stage in ("spe", "min", *streams):
                (branch / f"{stage}.mdin").write_text(
                    native_input(
                        source,
                        record["qmmask"],
                        record["active_mask"],
                        stage.split("_")[0],
                        streams[stage] if stage in streams else seed,
                    )
                )
        state_records[state] = record
    snapshot = destination / "source" / "nyl12_covalent"
    snapshot.mkdir(parents=True)
    for name in (
        "__init__",
        "hydration_pair_contracts",
        "hydration_pair_prepare",
        "hydration_pair_runtime",
        "hydration_pair_native",
        "hydration_pair_periodic",
        "hydration_pair_seeds",
        "hydration_pair_adoption",
        "hydration_pair_gates",
        "deacylation_hydration",
        "dftb_scc_validation",
        "neb_umbrella_inputs",
        "jobs",
    ):
        shutil.copy2(repo / f"src/nyl12_covalent/{name}.py", snapshot / f"{name}.py")
    for filename in (
        "run_hydration_product_pair.py",
        "record_agent_action.py",
        "run_nyl12_job.py",
    ):
        shutil.copy2(repo / "scripts" / filename, destination / filename)
    (destination / "source/src").symlink_to(".")
    manifest = dict(
        created_utc=datetime.now(timezone.utc).isoformat(),
        scope="PI-authorized matched MM-water hydration after retained/removed product; nonequilibrium diagnostic",
        lead_chemistry_approved=True,
        parent=str(parent),
        parent_partition=parent_partition,
        all_waters_MM=True,
        inserted_waters=0,
        states=state_records,
        engine=cfg["sander"],
        parameters=cfg["dftb_parameters_sha256"],
        source_sha256={
            str(p.relative_to(destination)): digest(p) for p in snapshot.glob("*.py")
        },
        input_sha256={
            str(p.relative_to(destination)): digest(p)
            for p in destination.rglob("*")
            if p.is_file() and "source" not in p.relative_to(destination).parts
        },
        acceptance="process/SCC/charge/boundary/chemical/finite-force; sampling convergence not claimed",
    )
    write_json(destination / "manifest.json", manifest)
