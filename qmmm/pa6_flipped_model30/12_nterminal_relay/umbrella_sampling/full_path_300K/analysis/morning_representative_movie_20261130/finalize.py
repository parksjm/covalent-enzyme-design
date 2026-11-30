"""Assemble exact native records and verify the complete representative scene."""

from __future__ import annotations

import json
from pathlib import Path
import shutil
import struct
import subprocess

import numpy as np

from movie_checks import full_tcl, sha
from prepare import BASE, FREEZE, WORK
from nyl12_covalent.active_site_geometry import angle_degrees, projected_herschlag_phi
from nyl12_covalent.relay_pooled_estimator import make_projections
from nyl12_covalent.vmd_export_io import record, validate_dcd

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


def main() -> None:
    """Write a portable DCD, prove framezero chemistry and audit every jump."""
    selection = json.loads((WORK / "selection_with_native_sources.json").read_text())
    frames = selection["frames"]
    old = Path(selection["previous_bundle"])
    bundle = WORK / "publication_pending"
    bundle.mkdir()
    for name in ["path.parm7", "qm_indices.json"]:
        shutil.copy2(old / name, bundle / name)
    mapping = json.loads((bundle / "qm_indices.json").read_text())[
        "original_to_stripped_index_0based"
    ]
    roles = {k: mapping[str(v)] for k, v in ROLES.items()}
    xyz = np.empty((len(frames), len(mapping), 3), dtype=np.float32)
    boxes = np.empty((len(frames), 6))
    seen = set()
    for path in WORK.glob("native_*.npz"):
        with np.load(path) as data:
            for i, output in enumerate(data["output_ids"]):
                if int(output) in seen:
                    raise ValueError("Duplicate extracted output frame")
                seen.add(int(output))
                xyz[output] = data["coordinates"][i]
                boxes[output] = data["boxes"][i]
    if seen != set(range(len(frames))) or not np.isfinite(xyz).all():
        raise ValueError("Missing or invalid native frame")
    with (old / "path.dcd").open("rb") as stream:
        header, title = bytearray(record(stream)), record(stream)
    control = list(struct.unpack("<20i", header[4:]))
    control[0], control[3] = len(frames), len(frames) * control[2]
    header[4:] = struct.pack("<20i", *control)
    with (bundle / "path.dcd").open("xb") as stream:

        def write_record(data: bytes) -> None:
            """Write one explicitly sized Fortran record."""
            stream.write(
                struct.pack("<i", len(data)) + data + struct.pack("<i", len(data))
            )

        for payload in [header, title, struct.pack("<i", len(mapping))]:
            write_record(payload)
        for coordinates, box in zip(xyz, boxes):
            write_record(
                np.array(
                    [box[0], box[5], box[1], box[4], box[3], box[2]], dtype="<f8"
                ).tobytes()
            )
            for axis in range(3):
                write_record(coordinates[:, axis].astype("<f4").tobytes())
    validation = validate_dcd(bundle / "path.dcd", list(zip(xyz, boxes)))
    # Decode the actual output again; geometry acceptance never uses a startup frame.
    with (bundle / "path.dcd").open("rb") as stream:
        record(stream)
        record(stream)
        record(stream)
        decoded = []
        for _ in frames:
            record(stream)
            decoded.append(
                np.stack(
                    [np.frombuffer(record(stream), dtype="<f4") for _ in range(3)],
                    axis=1,
                )
            )
    a = {k: np.array(decoded)[:, i].astype(float) for k, i in roles.items()}
    d = np.column_stack(
        [np.linalg.norm(a[left] - a[right], axis=1) for left, right in PAIRS]
    )
    target = np.array([f["distances_A"] for f in frames])
    error = float(np.max(np.abs(d - target)))
    if error > 5e-5:
        raise ValueError(f"Decoded native five-distance mismatch: {error}")
    q = np.column_stack((d[:, 1] - d[:, 0], d[:, 2] - d[:, 3], d[:, 3] - d[:, 4]))
    source = json.loads((FREEZE / "canonical_sources.json").read_text())
    progress = make_projections(q, source["config"])["BGP"]["values"]
    expected_s = np.array([f["true_BGP_s"] for f in frames])
    if np.max(np.abs(progress - expected_s)) > 1e-5 or np.any(np.diff(progress) < 0):
        raise ValueError("Decoded true BGP ordering mismatch")
    first = dict(
        zip(
            ["C_OG1_A", "C_N_A", "OG1_HG1_A", "Nalpha_HG1_A", "Nleave_HG1_A"],
            d[0].tolist(),
        )
    )
    first.update(
        phi_deg=projected_herschlag_phi(
            *(a[k][0] for k in ["og1", "oxygen", "carbon", "leaving_n", "adjacent_c"])
        ),
        bd_deg=angle_degrees(*(a[k][0] for k in ["og1", "carbon", "oxygen"])),
        oxygen_phe_A=float(np.linalg.norm(a["oxygen"][0] - a["phe_n"][0])),
        oxygen_asn_A=float(np.linalg.norm(a["oxygen"][0] - a["asn_nd2"][0])),
    )
    if not (
        2.4 <= first["C_OG1_A"] <= 3.5
        and 1.2 <= first["C_N_A"] <= 1.5
        and first["OG1_HG1_A"] <= 1.2
        and first["phi_deg"] > 0
        and 95 <= first["bd_deg"] <= 125
        and max(first["oxygen_phe_A"], first["oxygen_asn_A"]) <= 3.5
    ):
        raise ValueError("Actual bound productive E-S frame0 rejected")
    jumps = np.max(np.abs(np.diff(d, axis=0)), axis=1)
    text = (old / "view_path.vmd").read_text()
    text = text.replace(
        "ILLUSTRATIVE representative path", "REPRESENTATIVE ENSEMBLE MONTAGE"
    )
    text = text.replace(
        "120 native snapshots; actual bound frame0; not populations or continuous dynamics",
        "120 canonical174 native snapshots; bound actual frame0; ensemble montage, not MD or IRC",
    )
    (bundle / "view_path.vmd").write_text(text)
    full_tcl(
        bundle,
        WORK / "test_neb_us_movie_loading.py",
        WORK / "viewer_fixture.log",
        len(mapping),
        len(frames),
    )
    shutil.copy2(
        WORK / "selection_with_native_sources.json", bundle / "selection_manifest.json"
    )
    shutil.copy2(
        FREEZE / "canonical_sources.json",
        bundle / "complete_native_source_manifest.json",
    )
    manifest = dict(
        frames=len(frames),
        atoms=len(mapping),
        frame_plan=frames,
        actual_initial_frame0based=0,
        first_frame_geometry=first,
        first_frame_source_native_hash_verified=True,
        coordinate_verification=validation,
        five_distance_cache_max_error_A=error,
        true_BGP_backsteps=0,
        BGP_implementation="smooth_progress(q, uniform_nodes(path,153),56.36835607868901)",
        canonical_sources_sha256=sha(FREEZE / "canonical_sources.json"),
        pool_sha256=sha(FREEZE / "pool.npz"),
        complete_native_rows=151200,
        independent_histories=174,
        trajectory_semantics="Representative ensemble montage; independent biased windows, not MD, IRC, kinetics or population sampling",
        continuity=dict(
            maximum_five_distance_jump_A=float(jumps.max()),
            median_five_distance_jump_A=float(np.median(jumps)),
            jumps_over_0_5_A=int(np.sum(jumps > 0.5)),
            all_jumps_A=jumps.tolist(),
        ),
        prior_complete2752_snapshot_archive=str(
            BASE
            / "vmd_progress/verified_relay_main100_supplement30_controls10_20261129_evening"
        ),
        complete_native_archive=str(FREEZE / "canonical_sources.json"),
        full_Tcl_fixture_passed=True,
        native_VMD_rendered=False,
        sampling_converged=False,
    )
    (bundle / "README.md").write_text(
        "Representative ensemble montage: 120 unchanged native snapshots selected against the canonical174-history,151200-observation PMF pool. Actual DCD frame0 is independently verified productive bound E-S. Frames follow true smooth BGP progress. Physical distances are not forced monotonic; independent biased histories can jump. This is not MD, IRC, kinetics or weighted population sampling. All151200 native observations remain in the complete source manifest; prior2752-snapshot archive is preserved. Existing0.2A style/colors/cartoons/camera retained. Strict complete Tcl fixture and native coordinate checks passed; native VMD image not rendered this refresh.\n"
    )
    manifest["file_sha256"] = {p.name: sha(p) for p in bundle.iterdir() if p.is_file()}
    (bundle / "manifest.json").write_text(json.dumps(manifest, indent=2) + "\n")
    (bundle / "SHA256SUMS.txt").write_text(
        "".join(
            f"{sha(p)}  {p.name}\n" for p in sorted(bundle.iterdir()) if p.is_file()
        )
    )
    subprocess.run(["sha256sum", "-c", "SHA256SUMS.txt"], cwd=bundle, check=True)
    (WORK / "geometry_acceptance.json").write_text(
        json.dumps(manifest | {"frame_plan": "see bundle"}, indent=2) + "\n"
    )


if __name__ == "__main__":
    main()
