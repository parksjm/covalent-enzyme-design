"""Extract explicitly indexed native snapshots without modifying native data."""

from __future__ import annotations

import hashlib
import json
from pathlib import Path
import sys

import numpy as np
from scipy.io import netcdf_file


def main(plan_path: Path, output: Path) -> None:
    """Hash trajectories and extract exact float32 coordinates and cells."""
    plan = json.loads(plan_path.read_text())
    kept = np.asarray(plan["kept_original_ids_1based"]) - 1
    xyz, box, ids, evidence = [], [], [], {}
    for row in plan["frames"]:
        source = Path(row["native_source"])
        if str(source) not in evidence:
            with source.open("rb") as stream:
                actual = hashlib.file_digest(stream, "sha256").hexdigest()
            if actual != row["native_trajectory_sha256"]:
                raise ValueError(f"Native trajectory changed: {source}")
            evidence[str(source)] = actual
        with netcdf_file(source, "r", mmap=False) as nc:
            frame = row["source_frame1based"] - 1
            xyz.append(np.asarray(nc.variables["coordinates"][frame])[kept].copy())
            box.append(
                np.r_[
                    nc.variables["cell_lengths"][frame],
                    nc.variables["cell_angles"][frame],
                ]
            )
        ids.append(row["output_frame0based"])
    np.savez(
        output, coordinates=np.asarray(xyz, dtype=np.float32), boxes=box, output_ids=ids
    )
    output.with_suffix(".json").write_text(
        json.dumps(
            dict(
                native_sources_sha256=evidence,
                frames=len(ids),
                atoms=len(kept),
                all_native_hashes_verified=True,
            ),
            indent=2,
        )
        + "\n"
    )


if __name__ == "__main__":
    main(Path(sys.argv[1]), Path(sys.argv[2]))
