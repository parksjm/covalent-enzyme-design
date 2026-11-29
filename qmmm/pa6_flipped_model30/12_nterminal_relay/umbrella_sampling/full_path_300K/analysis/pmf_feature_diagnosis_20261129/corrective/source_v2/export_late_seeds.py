"""Export four unchanged, bracketed late-delivery native frames on Azalea."""

from __future__ import annotations

import hashlib
import json
import logging
from pathlib import Path

import numpy as np
from parmed.amber import AmberParm, Rst7
from parmed.amber.mask import AmberMask
from scipy.io import netcdf_file

from nyl12_covalent.relay_umbrella_cv import raw_features

LOGGER = logging.getLogger(__name__)
BASE = Path(
    "/data/jpc/covalent-enzyme-design/qmmm/pa6_flipped_model30/12_nterminal_relay/umbrella_sampling/full_path_300K"
)
OUTPUT = BASE / "analysis/pmf_feature_diagnosis_20261129/corrective"


def digest(path: Path) -> str:
    """Return the SHA256 of an existing retained artifact."""
    return hashlib.sha256(path.read_bytes()).hexdigest()


def main() -> None:
    """Export exact native coordinates after time, CV, box and shared-shell gates."""
    rows = json.loads((OUTPUT / "confined_bracket_candidates.json").read_text())
    cfg = json.loads((BASE / "prepared.json").read_text())
    reference_path = BASE / cfg["windows"][0]["seed"]
    reference = Rst7.open(str(reference_path))
    reference_xyz = np.asarray(reference.coordinates).reshape(-1, 3)
    topology_path = BASE / "inputs/system.prmtop"
    topology = AmberParm(str(topology_path))
    active = np.asarray(
        AmberMask(topology, cfg["system"]["active_mask"]).Selection(), bool
    )
    if len(topology.atoms) != 104922 or sum(active) != 4165:
        raise ValueError("Native atom inventory or active shell differs")
    output = OUTPUT / "confined_seeds_export01"
    output.mkdir(exist_ok=False)
    results = []
    for index, row in enumerate(rows):
        native_index = row["native_history_index_0based"]
        stage_number = native_index // 100 + 3
        frame = native_index % 100
        window = row["state_id"].split("/")[1]
        stage = BASE / window / f"{stage_number:02d}_production_5ps"
        trajectory_path = stage / "trajectory.nc"
        with netcdf_file(trajectory_path, "r", mmap=False) as trajectory:
            xyz = np.array(trajectory.variables["coordinates"][frame], dtype=float)
            lengths = np.array(trajectory.variables["cell_lengths"][frame], dtype=float)
            angles = np.array(trajectory.variables["cell_angles"][frame], dtype=float)
            time_ps = float(trajectory.variables["time"][frame])
        box = np.r_[lengths, angles]
        if not np.isfinite(xyz).all() or xyz.shape != (104922, 3):
            raise ValueError("Nonfinite or invalid native frame")
        actual = raw_features(xyz, box)
        error = max(
            abs(actual[name] - value)
            for name, value in zip(
                ["q_acyl", "q_act", "q_del"], row["actual_q"], strict=True
            )
        )
        exterior = float(np.max(abs(xyz[~active] - reference_xyz[~active])))
        if error > 1e-5 or exterior > 1e-6 or np.max(abs(box - reference.box)) > 1e-5:
            raise ValueError(
                f"Native export parity failed CV={error} exterior={exterior}"
            )
        # Native production stages reset local time; record native time without guessing.
        seed = Rst7(natom=len(xyz))
        seed.coordinates = xyz
        seed.box = box
        seed.time = time_ps
        path = output / f"late_{index + 1:02d}_{row['role']}.ncrst"
        seed.write(str(path), netcdf=True)
        results.append(
            dict(
                row,
                seed=str(path),
                seed_sha256=digest(path),
                trajectory=str(trajectory_path),
                trajectory_sha256=digest(trajectory_path),
                frame_1based=frame + 1,
                native_time_ps=time_ps,
                actual_features_A=actual,
                max_cv_error_A=error,
                common_reference=str(reference_path),
                common_reference_sha256=digest(reference_path),
                frozen_exterior_max_abs_A=exterior,
                topology_sha256=digest(topology_path),
                coordinate_modification="none",
                production_included=False,
            )
        )
        LOGGER.info("Exported %s frozen_delta=%g", path.name, exterior)
    (output / "acceptance.json").write_text(
        json.dumps(dict(passed=True, seeds=results), indent=2) + "\n"
    )


if __name__ == "__main__":
    logging.basicConfig(level=logging.INFO)
    main()
