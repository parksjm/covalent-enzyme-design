"""Prepare an explicit paired-start attack-tail extension without launching MD."""

from __future__ import annotations

import argparse
import json
from pathlib import Path
from typing import Any

import numpy as np
import parmed
from parmed.amber import Rst7
from parmed.amber.mask import AmberMask

from nyl12_covalent.neb_umbrella_campaign import digest
from nyl12_covalent.neb_umbrella_observables import (
    frame_observables,
    topology_proton_pool,
)
from nyl12_covalent.relay_activation_support import prepare_reviewed_targets
from nyl12_covalent.relay_targeted import verify_target
from nyl12_covalent.relay_umbrella_diagnostics import ROLES

ROOT = Path("/data/jpc/covalent-enzyme-design")
BASE = (
    ROOT
    / "qmmm/pa6_flipped_model30/12_nterminal_relay/umbrella_sampling/full_path_300K"
)
WORK = Path(__file__).resolve().parent
PARENT = BASE / "additional_sampling_20261126/prepared.json"
OUTPUT = PARENT.parent / "delivery_support_extension_20261128"
KINDS = ("c1_d013", "c1_d012", "c2_d013", "c2_d014")


def validate_config(config: dict[str, Any]) -> None:
    """Require the lead-approved two physical bias centers."""
    if config["centers_A"] != [[0.75, 1.3], [0.85, 1.1]]:
        raise ValueError("Unexpected delivery support centers")
    if config["initial_seed"] != 2030140000:
        raise ValueError("Unexpected independent seed namespace")


def build_targets(
    config: dict[str, Any], parent: dict[str, Any], used: set[int]
) -> list[dict[str, Any]]:
    """Prepare paired starts with distinct upstream delivery histories."""
    validate_config(config)
    specs = [("c1_d013", "delivery_full_013", "17", 63, 79.15),
             ("c1_d012", "delivery_full_012", "09", 58, 38.9),
             ("c2_d013", "delivery_full_013", "10", 12, 41.6),
             ("c2_d014", "delivery_full_014", "11", 22, 47.1)]
    targets = []
    for i, (kind, window, stage, frame, time) in enumerate(specs):
        source = WORK / "seeds" / f"{kind}.ncrst"
        seed = config["initial_seed"] + 20 * i
        stage_seeds = set(range(seed, seed + 8))
        if stage_seeds & used:
            raise ValueError("Velocity seed collision")
        used.update(stage_seeds)
        targets.append(dict(
            label=f"delivery_support_{kind}", source_restart=str(source),
            source_restart_sha256=digest(source), initial_ig=seed,
            feature_names=["q_acyl", "q_act"],
            centers_A=config["centers_A"][i // 2], k=25,
            source_lineage=dict(start_kind=kind, source_state=f"main57/{window}",
                source_host="azalea", raw_source=str(BASE/window/f"{stage}_production_5ps/raw_features.csv"),
                trajectory=str(BASE/window/f"{stage}_production_5ps/trajectory.nc"),
                trajectory_frame_1based=frame, native_time_ps=time),
            validation=dict(q_del_restrained=False, parent_scientific_approval=True)))
    return targets


def seed_acceptance(parent: dict[str, Any]) -> dict[str, Any]:
    """Check actual topology, proton owners, coordinates and shared frozen shell."""
    topology = Path(parent["topology"])
    top = parmed.load_file(str(topology))
    qm = [
        i + 1 for i in AmberMask(top, parent["system"]["qm_atom_ids_mask"]).Selected()
    ]
    active = list(AmberMask(top, parent["system"]["active_mask"]).Selected())
    if (len(top.atoms), len(qm), len(active), parent["system"]["qm_charge"]) != (
        104922,
        98,
        4165,
        -2,
    ):
        raise ValueError("Native atom inventory or charge changed")
    pool, initial, owners = topology_proton_pool(topology, qm)
    receipts = {}
    frozen = np.ones(len(top.atoms), dtype=bool)
    frozen[active] = False
    coordinates = []
    for kind in KINDS:
        source = WORK / "seeds" / f"{kind}.ncrst"
        rst = Rst7.open(str(source))
        xyz = np.asarray(rst.coordinates).reshape(-1, 3)
        if not np.isfinite(xyz).all():
            raise ValueError("Nonfinite seed coordinates")
        obs = frame_observables(xyz, np.asarray(rst.box), ROLES, pool, owners, initial)
        if [obs[k] for k in ("hg1_owner", "nalpha_h1_owner", "nalpha_h2_owner")] != [
            19929,
            13905,
            13905,
        ]:
            raise ValueError("Audited ES proton inventory changed")
        if not (obs["r_c_og1"] < 1.7 and obs["r_nleave_hg1"] < 1.2):
            raise ValueError("Source lost covalent acyl/proton-delivery geometry")
        receipts[kind] = dict(
            source=str(source), sha256=digest(source), observables=obs
        )
        coordinates.append(xyz)
    deviation = max(float(np.max(np.abs(xyz[frozen] - coordinates[0][frozen])))
                    for xyz in coordinates[1:])
    if deviation >= 1e-3:
        raise ValueError("Frozen shell differs between starts")
    return dict(
        accepted=True,
        system=parent["system"],
        topology_sha256=digest(topology),
        seeds=receipts,
        frozen_shell_max_abs_A=deviation,
        protonation_evidence="Actual topology and owners: HG1 on substrate Nleave atom19929; two Nalpha protons on atom13905. No state edited.",
        scientific_acceptance="Input chemistry only; no equilibrium or stationary-point claim",
    )


def main() -> None:
    """Freeze explicit targets, inherited Hamiltonian and preparation receipts."""
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--config", type=Path, required=True)
    args = parser.parse_args()
    if OUTPUT.exists():
        raise FileExistsError(OUTPUT)
    config = json.loads(args.config.read_text())
    if PARENT.with_suffix(".sha256").read_text().strip() != digest(PARENT):
        raise ValueError("Parent manifest identity changed")
    parent = json.loads(PARENT.read_text())
    for name, expected in parent["frozen_files_sha256"].items():
        if digest(PARENT.parent / name) != expected:
            raise ValueError(f"Parent scientific frozen file changed: {name}")
    # The explicit existing manifests are supplied by config, never guessed if absent.
    manifests = [Path(p) for p in config["existing_prepared"]]
    before = {str(p): digest(p) for p in manifests}
    used = {
        s["seed"]
        for p in manifests
        for r in json.loads(p.read_text())["windows"]
        for s in r["stages"]
    }
    targets = build_targets(config, parent, used)
    chemistry = seed_acceptance(parent)
    chemistry_path = WORK / "input_chemical_acceptance.json"
    chemistry_path.write_text(json.dumps(chemistry, indent=2) + "\n")
    plan = dict(parent["targets_plan"])
    sources = {str(p.resolve()): digest(p) for p in WORK.glob("*.py")}
    source_root = WORK / "source/src"
    sources.update(
        {str(p): digest(p) for p in (source_root / "nyl12_covalent").glob("*.py")}
    )
    sources.update(
        {
            str(args.config.resolve()): digest(args.config),
            str(chemistry_path): digest(chemistry_path),
        }
    )
    source_manifest = {
        str(source_root / Path(name).relative_to(ROOT / "src"))
        if Path(name).is_relative_to(ROOT / "src")
        else name: value
        for name, value in parent["targets_plan"]["source_manifest"].items()
    }
    source_manifest.update(sources)
    plan.update(
        parent_prepared=str(PARENT),
        output=str(OUTPUT),
        targets=targets,
        source_manifest=source_manifest,
        validation=dict(
            status="prepared_not_launched",
            physical_hamiltonian_unchanged=True,
            source_system=parent["system"],
            target_count=len(targets),
            q_del_unrestrained=True,
            initial_production_discard_ps=5,
            hypothesis=config["hypothesis"],
            parent_manifests_sha256=before,
        ),
    )
    plan_path = WORK / "delivery_support_targets_plan.json"
    plan_path.write_text(json.dumps(plan, indent=2) + "\n")

    def validate(target_rows: list[dict[str, Any]]) -> None:
        if target_rows != targets:
            raise ValueError("Targets differ from explicit reviewed configuration")

    prepared = prepare_reviewed_targets(plan_path, OUTPUT.name, validate)
    cfg = verify_target(prepared, digest(prepared))
    if cfg["system"] != parent["system"] or any(
        len(r["stages"]) != 8 for r in cfg["windows"]
    ):
        raise ValueError("Inherited Hamiltonian or stages changed")
    if any(digest(Path(p)) != value for p, value in before.items()):
        raise ValueError("Existing scientific manifest changed")
    receipt = dict(
        status="prepared_not_launched",
        prepared=str(prepared),
        sha256=digest(prepared),
        histories=len(targets),
        stages_per_history=8,
        equilibration_ps=5,
        production_ps=30,
        initial_production_discard_ps=5,
        old_manifests_unchanged=before,
        unique_velocity_seeds=True,
        chemical_acceptance_sha256=digest(chemistry_path),
        release_gate="Root final chemistry/resource audit; no transfer or launch by preparation",
    )
    (WORK / "preparation_acceptance.json").write_text(
        json.dumps(receipt, indent=2) + "\n"
    )


if __name__ == "__main__":
    main()
