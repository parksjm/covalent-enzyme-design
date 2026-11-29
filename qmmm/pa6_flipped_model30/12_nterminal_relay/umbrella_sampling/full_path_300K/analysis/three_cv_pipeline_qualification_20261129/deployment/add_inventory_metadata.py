"""Record measured initial proton owners without changing simulation payloads."""

import hashlib
import json
import logging
from pathlib import Path
import shutil

import numpy as np
import parmed
from parmed.amber import Rst7
from parmed.amber.mask import AmberMask

LOGGER = logging.getLogger(__name__)


def digest(path: Path) -> str:
    """Return the SHA256 identity of a retained artifact."""
    return hashlib.sha256(path.read_bytes()).hexdigest()


def main() -> None:
    """Validate initial owners and version metadata, preserving all MD inputs."""
    preparation = Path(__file__).resolve().parents[1] / "preparation"
    plan_path = preparation / "plan.json"
    prepared = preparation / "joint_controls/prepared.json"
    cfg = json.loads(prepared.read_text())
    plan = json.loads(plan_path.read_text())
    top = parmed.load_file(cfg["topology"])
    qm = list(AmberMask(top, cfg["system"]["qm_atom_ids_mask"]).Selected())
    heavy = np.array([i for i in qm if top.atoms[i].atomic_number > 1])
    residue = top.atoms[13904].residue
    hydrogens = [
        next(a.idx for a in residue if a.name == name) for name in ("HG1", "H1", "H2")
    ]
    targets = {row["label"]: row for row in plan["targets"]}
    measured = []
    for row in cfg["windows"]:
        xyz = np.asarray(
            Rst7.open(str(prepared.parent / row["seed"])).coordinates
        ).reshape(-1, 3)
        owners = [
            int(heavy[np.argmin(np.linalg.norm(xyz[heavy] - xyz[h], axis=1))] + 1)
            for h in hydrogens
        ]
        expected = [row["source_lineage"]["hg1_owner"], 13905, 13905]
        if owners != expected:
            raise ValueError(f"Initial proton inventory mismatch: {row['label']}")
        metadata = {
            "expected_tracked_hydrogen_owners": owners,
            "inventory_role": "Measured initial reference; never censor dynamics",
        }
        row["validation"].update(metadata)
        targets[row["label"]].setdefault("validation", {}).update(metadata)
        measured.append({"label": row["label"], "owners": owners})
    archive = preparation / "clutter/metadata_before_inventory"
    archive.mkdir(parents=True, exist_ok=False)
    for path in (plan_path, prepared, prepared.with_suffix(".sha256")):
        shutil.copy2(path, archive / path.name)
    original_sha = digest(prepared)
    plan_path.write_text(json.dumps(plan, indent=2) + "\n")
    cfg["targets_plan"] = plan
    cfg["target_plan_sha256"] = digest(plan_path)
    cfg["inventory_metadata_provenance"] = {
        "previous_prepared_sha256": original_sha,
        "native_payload_bytes_changed": False,
        "hydrogen_atom_ids": [i + 1 for i in hydrogens],
    }
    for name, expected in cfg["frozen_files_sha256"].items():
        if digest(prepared.parent / name) != expected:
            raise ValueError(f"Native payload changed: {name}")
    prepared.write_text(json.dumps(cfg, indent=2) + "\n")
    prepared.with_suffix(".sha256").write_text(digest(prepared) + "\n")
    (preparation / "initial_inventory_acceptance.json").write_text(
        json.dumps(
            {
                "passed": True,
                "histories": measured,
                "native_payload_bytes_changed": False,
            },
            indent=2,
        )
        + "\n"
    )
    LOGGER.info("Verified initial proton inventories for %d histories", len(measured))


if __name__ == "__main__":
    logging.basicConfig(level=logging.INFO)
    main()
