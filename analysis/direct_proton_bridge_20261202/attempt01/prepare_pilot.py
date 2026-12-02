"""Prepare four unchanged-physics DIRECT midpoint proton-coordinate checks."""

import hashlib
import json
from pathlib import Path
import re
import shutil

import numpy as np
import parmed
from parmed.amber import Rst7
from parmed.amber.mask import AmberMask

from nyl12_covalent.relay_umbrella_cv import FEATURES, RelayBiasWindow

BASE = Path(__file__).resolve().parent


def digest(path: Path) -> str:
    """Return an existing source artifact's SHA-256."""
    return hashlib.sha256(path.read_bytes()).hexdigest()


def main() -> None:
    """Freeze exact native seeds, literal original restraints and prospective gates."""
    parent = json.loads((BASE / "parent_prepared.json").read_text())
    old = json.loads((BASE / "original63_prepared.json").read_text())
    proof = json.loads((BASE / "native_build_acceptance.json").read_text())
    if not proof["build_parity_accepted"]:
        raise ValueError("Actual DIRECT build equivalence required")
    topology = parmed.load_file(str(BASE / "system.prmtop"))
    active = np.asarray(
        AmberMask(topology, parent["active_mask"]).Selection(), dtype=bool
    )
    reference = Rst7.open(old["windows"][25]["seed"])
    baseline = np.asarray(reference.coordinates).reshape(-1, 3)
    seeds = {}
    for owner in ("OG", "Nalpha"):
        path = BASE / f"seed_{owner}.ncrst"
        restart = Rst7.open(str(path))
        xyz = np.asarray(restart.coordinates).reshape(-1, 3)
        if not np.array_equal(xyz[~active], baseline[~active]):
            raise ValueError("Pilot source differs from exact legacy frozen exterior")
        seeds[owner] = {
            "file": str(path),
            "sha256": digest(path),
            "frozen_exterior_exact_original": True,
            "frozen_exterior_array_sha256": hashlib.sha256(
                xyz[~active].tobytes()
            ).hexdigest(),
        }
    old_biases = []
    for row in old["windows"]:
        b = row["bias"]
        old_biases.append(
            {
                "feature_names": ["q_acyl", "q_h"],
                "centers_A": [b["q_acyl_center"], b["q_h_center"]],
                "force_constants": [b["k_acyl"], b["k_h"]],
                "outer_extent_A": b["outer_extent"],
            }
        )
    center = old_biases[25]["centers_A"]
    source = (BASE / "source.mdin").read_text()
    rows = []
    for index, (target, owner) in enumerate(
        ((-0.3, "OG"), (-0.3, "Nalpha"), (0.3, "OG"), (0.3, "Nalpha"))
    ):
        label = f"qact_{'minus' if target < 0 else 'plus'}03_{owner}"
        folder = BASE / label
        folder.mkdir()
        shutil.copy2(BASE / f"seed_{owner}.ncrst", folder / "seed.ncrst")
        bias = {
            "feature_names": ["q_acyl", "q_h", "q_act"],
            "centers_A": [*center, target],
            "force_constants": [100, 100, 10],
            "outer_extent_A": 10.0,
        }
        RelayBiasWindow(**bias)
        rst = (BASE / "old_twoCV.RST").read_text() + FEATURES["q_act"].amber_restraint(
            target, 10
        )
        stages = []
        for number, (name, steps) in enumerate(
            (
                ("00_canary", 100),
                ("01_equilibration", 10000),
                ("02_production_5ps", 10000),
                ("03_production_10ps", 10000),
                ("04_production_15ps", 10000),
            )
        ):
            stage = folder / name
            stage.mkdir()
            text = re.sub(r"\bnstlim=\d+", f"nstlim={steps}", source)
            text = re.sub(r"\big=\d+", f"ig={203202100 + index * 100 + number}", text)
            if number == 0:
                text = text.replace("irest=1, ntx=5", "irest=0, ntx=1")
                text = text.replace("temp0=300.0", "temp0=300.0, tempi=300.0")
                text = text.replace("ntpr=100, ntwx=100", "ntpr=10, ntwx=10")
            (stage / "run.mdin").write_text(text)
            (stage / "umbrella.RST").write_text(rst)
            stages.append({"label": name, "steps": steps})
        rows.append(
            {
                "label": label,
                "start_owner": owner,
                "seed": str(folder / "seed.ncrst"),
                "bias": bias,
                "stages": stages,
            }
        )
    cfg = {
        "topology": str(BASE / "system.prmtop"),
        "roles_1based": parent["roles_1based"],
        "active_mask": parent["active_mask"],
        "qm_ids": parent["qm_ids"],
        "active_ids_0based": np.flatnonzero(active).tolist(),
        "temperature_gate_K": [250, 350],
        "windows": rows,
        "all_biases": old_biases + [r["bias"] for r in rows],
        "old63_count": 63,
        "native_build_proof_sha256": digest(BASE / "native_build_acceptance.json"),
        "source_seeds": seeds,
        "old_frozen_reference_sha256": digest(Path(old["windows"][25]["seed"])),
        "engine_sha256": "f8b7e69ed0f45535746b92b7046a45b6630d37e8c34e7ce3ac27dbe544e6b8e4",
        "parameter_sha256": json.loads((BASE / "parameters.json").read_text()),
        "deadline_utc": "2026-12-04T13:23:07+00:00",
        "elapsed_limit_hours": 48,
        "production_ps": 15,
        "production_discard_once_ps": 5,
        "sampling_converged": False,
        "accepted_for_pooling": False,
        "physics": "Exact originalDIRECT qmmm1e-10,noexplicit tight_p_conv;64bitfrozen exterior; no relayboundary substitution",
    }
    (BASE / "prepared.json").write_text(json.dumps(cfg, indent=2) + "\n")
    hashes = {
        str(p.relative_to(BASE)): digest(p)
        for p in BASE.rglob("*")
        if p.is_file() and "__pycache__" not in str(p) and p.name != "manifest.json"
    }
    (BASE / "manifest.json").write_text(json.dumps(hashes, indent=2) + "\n")


if __name__ == "__main__":
    main()
