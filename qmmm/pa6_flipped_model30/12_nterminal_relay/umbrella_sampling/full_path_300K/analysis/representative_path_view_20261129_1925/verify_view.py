"""Independently recompute physical distances from every selected DCD frame."""

from __future__ import annotations

import csv
import json
from pathlib import Path
import struct
import sys

import numpy as np
from scipy.io import netcdf_file
from nyl12_covalent.active_site_geometry import angle_degrees, projected_herschlag_phi
from nyl12_covalent.vmd_export_io import record

WORK = Path(__file__).resolve().parent
CAMPAIGN = WORK.parents[1]
ROLES = dict(
    carbon=19916,
    oxygen=19917,
    leaving_n=19929,
    og1=13916,
    hg1=13917,
    thr_n=13905,
    phe_n=1638,
    asn_nd2=2732,
    adjacent_c=19915,
)
PAIRS = [
    ("carbon", "og1"),
    ("carbon", "leaving_n"),
    ("og1", "hg1"),
    ("thr_n", "hg1"),
    ("leaving_n", "hg1"),
]
KEYS = ["r_c_og1", "r_c_n", "r_og1_hg1", "r_nalpha_hg1", "r_nleave_hg1"]


def verify(bundle: Path) -> None:
    """Check selected physical distances, native first frame, and bound geometry."""
    m = json.loads((bundle / "manifest.json").read_text())
    mapping = json.loads((bundle / "qm_indices.json").read_text())[
        "original_to_stripped_index_0based"
    ]
    roles = {k: mapping[str(v)] for k, v in ROLES.items()}
    rows = []
    cache = (
        CAMPAIGN / "analysis/latest_refresh_20261129_1800/reactive_support/frames.npz"
    )
    maximum = 0.0
    with np.load(cache) as native, (bundle / "path.dcd").open("rb") as stream:
        controls = struct.unpack("<20i", record(stream)[4:])
        record(stream)
        atoms = struct.unpack("<i", record(stream))[0]
        assert controls[0] == m["frames"] and atoms == m["atoms"]
        for i, frame in enumerate(m["frame_plan"]):
            record(stream)
            xyz = np.stack(
                [np.frombuffer(record(stream), dtype="<f4") for _ in range(3)], axis=1
            ).astype(float)
            a = {k: xyz[v] for k, v in roles.items()}
            d = [float(np.linalg.norm(a[left] - a[right])) for left, right in PAIRS]
            pool = frame["frozen_PMF_dataset_row0based"]
            error = max(
                abs(value - float(native[k][pool])) for k, value in zip(KEYS, d)
            )
            maximum = max(maximum, error)
            if error > 5e-5:
                raise ValueError("Five-distance native-cache mismatch")
            row = dict(
                output_frame0based=i,
                pool_row0based=pool,
                true_BGP_s=frame["true_BGP_s"],
                **dict(zip(KEYS, d)),
            )
            row.update(
                oxygen_phe_n_A=float(np.linalg.norm(a["oxygen"] - a["phe_n"])),
                oxygen_asn_nd2_A=float(np.linalg.norm(a["oxygen"] - a["asn_nd2"])),
                bd_deg=angle_degrees(a["og1"], a["carbon"], a["oxygen"]),
                phi_deg=projected_herschlag_phi(
                    a["og1"], a["oxygen"], a["carbon"], a["leaving_n"], a["adjacent_c"]
                ),
            )
            rows.append(row)
            if i == 0:
                source = Path(frame["source"])
                if not source.is_file():
                    raise FileNotFoundError(source)
                kept = sorted(mapping, key=lambda k: mapping[k])
                with netcdf_file(source, "r", mmap=False) as nc:
                    raw = np.asarray(
                        nc.variables["coordinates"][frame["source_frame1based"] - 1],
                        float,
                    )[np.array(kept, int) - 1]
                if not np.array_equal(raw, xyz):
                    raise ValueError("First all-atom native mismatch")
        if stream.read(1):
            raise ValueError("Trailing DCD bytes")
    first = rows[0]
    if not (
        first["pool_row0based"] == 130299
        and first["phi_deg"] > 0
        and 95 <= first["bd_deg"] <= 125
        and max(first["oxygen_phe_n_A"], first["oxygen_asn_nd2_A"]) <= 3.5
    ):
        raise ValueError("Bound framezero geometry rejected")
    with (WORK / "selected_geometry.csv").open("w") as handle:
        writer = csv.DictWriter(handle, fieldnames=list(first))
        writer.writeheader()
        writer.writerows(rows)
    result = dict(
        accepted=True,
        frames=len(rows),
        five_distance_native_cache_max_error_A=maximum,
        first_frame_all_atoms_exact_native_parity=True,
        first_frame_geometry=first,
        true_BGP_backsteps=int(np.sum(np.diff([r["true_BGP_s"] for r in rows]) < 0)),
        native_VMD_rendered=False,
    )
    (WORK / "geometry_acceptance.json").write_text(json.dumps(result, indent=2) + "\n")


if __name__ == "__main__":
    verify(Path(sys.argv[1]))
