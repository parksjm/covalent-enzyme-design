"""Export source-verified snapshots for one host from a frozen pooled selection."""

from __future__ import annotations
import argparse
import hashlib
import json
import logging
from pathlib import Path
import numpy as np
from parmed.amber import AmberParm
from scipy.io import netcdf_file
from nyl12_covalent.neb_us_movie import _cpptraj, _validate_block
from nyl12_covalent.vmd_export_io import record, validate_dcd
from repair_dcd_cell_metadata import repair_cell_metadata

WORK = Path(__file__).resolve().parent


def sha(path: Path) -> str:
    """Return an input or payload SHA256 digest."""
    with path.open("rb") as stream:
        return hashlib.file_digest(stream, "sha256").hexdigest()


def main() -> None:
    """Validate frozen native blocks and export two snapshots from each."""
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--host", required=True)
    args = parser.parse_args()
    plan = json.loads((WORK / "plan.json").read_text())
    reference = json.loads((WORK / "reference_manifest.json").read_text())
    topology = Path(plan["topology"])
    topology_hash = sha(topology)
    if topology_hash != plan["native_topology_sha256"]:
        raise ValueError("Native topology identity differs from frozen reference")
    parm = AmberParm(str(topology))
    kept = np.array(reference["original_atom_ids_1based"]) - 1
    states = []
    frames = []
    evidence = []
    commands = [f"parm {topology}"]
    target = WORK / f"export_{args.host}"
    target.mkdir()
    selected = [r for r in plan["blocks"] if r["host"] == args.host]
    if not selected:
        raise ValueError("No frozen native source blocks for requested host")
    for row in selected:
        receipt = Path(row["path"])
        if sha(receipt) != row["receipt_sha256"]:
            raise ValueError(
                "Frozen native scientific receipt changed: " + str(receipt)
            )
        block = receipt.parent
        trajectory, metadata = _validate_block(
            block, topology_hash, len(parm.atoms), [50, 100]
        )
        if sorted(metadata["observables"]["qm_atom_ids"]) != sorted(
            reference["qm_atom_ids_1based"]
        ):
            raise ValueError("Native QM atom identities changed")
        with netcdf_file(trajectory, "r", mmap=True) as nc:
            for index in [49, 99]:
                xyz = np.asarray(nc.variables["coordinates"][index, kept, :]).copy()
                box = np.r_[
                    nc.variables["cell_lengths"][index, :].copy(),
                    nc.variables["cell_angles"][index, :].copy(),
                ]
                time = float(nc.variables["time"][index])
                if not np.isfinite(xyz).all() or float(np.ptp(xyz, axis=0).max()) < 1:
                    raise ValueError("Invalid native display coordinates")
                states.append((xyz, box))
                frames.append(
                    dict(
                        row,
                        source=str(trajectory),
                        source_frame1based=index + 1,
                        native_time_ps=time,
                        production_time_ps=row["production_start_ps"]
                        + (index + 1) * 0.05,
                        periodic_box_A_deg=box.tolist(),
                        local_frame0based=len(frames),
                    )
                )
        commands.append(f"trajin {trajectory} 50 100 50")
        evidence.append(
            dict(
                path=str(trajectory),
                sha256=metadata["trajectory_sha256"],
                control_sha256=metadata["control_sha256"],
            )
        )
    mask = "@" + ",".join(map(str, reference["original_atom_ids_1based"]))
    commands.extend([f"strip !{mask}", "trajout raw.dcd dcd", "run", "quit"])
    script = target / "export.in"
    script.write_text("\n".join(commands) + "\n")
    _cpptraj(
        script,
        Path("/data/jpc/code/ambertools26/venv/bin/cpptraj"),
        target / "export.log",
    )
    repair = repair_cell_metadata(
        target / "raw.dcd", target / "part.dcd", [box for _, box in states], record
    )
    verification = validate_dcd(target / "part.dcd", states)
    result = dict(
        host=args.host,
        frames=len(frames),
        atoms=len(kept),
        frame_plan=frames,
        source_evidence=evidence,
        coordinate_verification=verification,
        cell_repair=repair,
        trajectory_sha256=sha(target / "part.dcd"),
        frozen_sources_sha256=plan["frozen_sources_sha256"],
        plan_sha256=sha(WORK / "plan.json"),
        exporter_sha256=sha(Path(__file__)),
    )
    (target / "manifest.json").write_text(json.dumps(result, indent=2) + "\n")
    logging.info(
        "Validated %d native frames from %d blocks on %s",
        len(frames),
        len(selected),
        args.host,
    )


if __name__ == "__main__":
    logging.basicConfig(level=logging.INFO, format="%(levelname)s %(message)s")
    main()
