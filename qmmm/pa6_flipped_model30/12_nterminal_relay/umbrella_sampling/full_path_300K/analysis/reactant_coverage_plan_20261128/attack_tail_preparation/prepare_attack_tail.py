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
PARENT = BASE / "activation_support_boundary_20261128/prepared.json"
OUTPUT = PARENT.parent / "attack_tail_extension"
KINDS = ("original_es", "dominant_es")


def validate_config(config: dict[str, Any]) -> None:
    """Require a bounded, explicitly enumerated paired-start grid."""
    centers = config["centers_A"]
    if len(centers) not in (4, 6) or len({tuple(c) for c in centers}) != len(centers):
        raise ValueError("Exactly four or six unique explicit centers required")
    if any(
        len(c) != 2 or c[0] not in (-2.3, -2.6) or c[1] not in (-1.0, -0.8, -0.6)
        for c in centers
    ):
        raise ValueError("Unapproved attack-tail center")
    if {c[0] for c in centers} != {-2.3, -2.6}:
        raise ValueError("Both approved attack-coordinate centers required")
    if config["initial_seed"] != 2030130000:
        raise ValueError("Use reserved independent velocity-seed namespace")


def build_targets(
    config: dict[str, Any], parent: dict[str, Any], used: set[int]
) -> list[dict[str, Any]]:
    """Build distinct histories while rejecting reused stage velocity seeds."""
    validate_config(config)
    sources = {
        kind: next(
            r for r in parent["windows"] if r["source_lineage"]["start_kind"] == kind
        )
        for kind in KINDS
    }
    if len({r["source_restart_sha256"] for r in sources.values()}) != 2:
        raise ValueError("Two different source structures required")
    targets = []
    for i, center in enumerate(config["centers_A"]):
        for j, kind in enumerate(KINDS):
            source = sources[kind]
            seed = config["initial_seed"] + 20 * (2 * i + j)
            stage_seeds = set(range(seed, seed + 8))
            if stage_seeds & used:
                raise ValueError("Velocity seed collision with existing history")
            used.update(stage_seeds)
            targets.append(
                dict(
                    label=f"attack_tail_{i + 1:02d}_{kind}",
                    source_restart=source["source_restart"],
                    source_restart_sha256=source["source_restart_sha256"],
                    initial_ig=seed,
                    feature_names=["q_acyl", "q_act"],
                    centers_A=center,
                    k=25,
                    source_lineage=source["source_lineage"],
                    validation=source["validation"],
                )
            )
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
        row = next(
            r for r in parent["windows"] if r["source_lineage"]["start_kind"] == kind
        )
        source = Path(row["source_restart"])
        if digest(source) != row["source_restart_sha256"]:
            raise ValueError("Native source structure changed")
        rst = Rst7.open(str(source))
        xyz = np.asarray(rst.coordinates).reshape(-1, 3)
        if not np.isfinite(xyz).all():
            raise ValueError("Nonfinite seed coordinates")
        obs = frame_observables(xyz, np.asarray(rst.box), ROLES, pool, owners, initial)
        if [obs[k] for k in ("hg1_owner", "nalpha_h1_owner", "nalpha_h2_owner")] != [
            13916,
            13905,
            13905,
        ]:
            raise ValueError("Audited ES proton inventory changed")
        if not (obs["r_c_n"] < 1.6 and obs["r_c_og1"] > 2.5):
            raise ValueError("Source no longer has audited ES connectivity")
        receipts[kind] = dict(
            source=str(source), sha256=digest(source), observables=obs
        )
        coordinates.append(xyz)
    deviation = float(np.max(np.abs(coordinates[0][frozen] - coordinates[1][frozen])))
    if deviation >= 1e-3:
        raise ValueError("Frozen shell differs between starts")
    return dict(
        accepted=True,
        system=parent["system"],
        topology_sha256=digest(topology),
        seeds=receipts,
        frozen_shell_max_abs_A=deviation,
        protonation_evidence="Actual topology and owners: HG1 on OG1 atom13916; two Nalpha protons on atom13905. No state edited.",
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
    plan_path = WORK / "attack_tail_targets_plan.json"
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
