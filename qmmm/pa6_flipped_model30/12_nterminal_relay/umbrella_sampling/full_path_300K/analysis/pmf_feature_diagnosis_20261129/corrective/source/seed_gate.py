"""Audit exact common frozen coordinates and measured seed proton inventories."""

from __future__ import annotations

import argparse
import json
import logging
from pathlib import Path

import numpy as np
import parmed
from parmed.amber import Rst7
from parmed.amber.mask import AmberMask

from nyl12_covalent.neb_umbrella_campaign import digest
from nyl12_covalent.neb_umbrella_observables import (
    frame_observables,
    topology_proton_pool,
)
from nyl12_covalent.relay_umbrella_diagnostics import ROLES


def audit(plan_path: Path, output: Path) -> None:
    """Fail changed physical inventories and retain full native seed observables."""
    if output.exists():
        raise FileExistsError(output)
    plan = json.loads(plan_path.read_text())
    parent_path = Path(plan["parent_prepared"])
    parent = json.loads(parent_path.read_text())
    top_path = Path(plan["topology"])
    top = parmed.load_file(str(top_path))
    qm = [
        index + 1
        for index in AmberMask(top, parent["system"]["qm_atom_ids_mask"]).Selected()
    ]
    active = np.asarray(
        AmberMask(top, parent["system"]["active_mask"]).Selection(), bool
    )
    if (len(top.atoms), len(qm), int(sum(active)), parent["system"]["qm_charge"]) != (
        104922,
        98,
        4165,
        -2,
    ):
        raise ValueError("Native atom, charge or active-shell inventory differs")
    ref_path = parent_path.parent / parent["windows"][0]["seed"]
    ref = Rst7.open(str(ref_path))
    reference = np.asarray(ref.coordinates).reshape(-1, 3)
    pool, initial, owners = topology_proton_pool(top_path, qm)
    seeds = {}
    for target in plan["targets"]:
        path = Path(target["source_restart"])
        if digest(path) != target["source_restart_sha256"]:
            raise ValueError("Seed hash changed before chemical audit")
        seed = Rst7.open(str(path))
        xyz = np.asarray(seed.coordinates).reshape(-1, 3)
        exterior = float(np.max(abs(xyz[~active] - reference[~active])))
        box_error = float(np.max(abs(seed.box - ref.box)))
        if not np.isfinite(xyz).all() or exterior > 1e-6 or box_error > 1e-5:
            raise ValueError("Common reference frozen exterior or box differs")
        obs = frame_observables(xyz, seed.box, ROLES, pool, owners, initial)
        keys = ["hg1_owner", "nalpha_h1_owner", "nalpha_h2_owner"]
        measured = [obs[key] for key in keys]
        if measured != target["validation"]["expected_tracked_hydrogen_owners"]:
            raise ValueError(
                f"Native tracked proton owners differ: {target['label']} {measured}"
            )
        seeds[str(path)] = dict(
            sha256=digest(path),
            observables=obs,
            frozen_exterior_max_abs_A=exterior,
            box_max_abs_error=box_error,
        )
    output.write_text(
        json.dumps(
            dict(
                passed=True,
                plan_sha256=digest(plan_path),
                common_reference=str(ref_path),
                common_reference_sha256=digest(ref_path),
                topology_sha256=digest(top_path),
                system=parent["system"],
                seeds=seeds,
            ),
            indent=2,
        )
        + "\n"
    )
    logging.info("Native seed gate passed for %d histories", len(seeds))


def main() -> None:
    """Run a seed audit with explicit immutable inputs and a new receipt path."""
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--plan", type=Path, required=True)
    parser.add_argument("--output", type=Path, required=True)
    args = parser.parse_args()
    logging.basicConfig(level=logging.INFO)
    audit(args.plan, args.output)


if __name__ == "__main__":
    main()
