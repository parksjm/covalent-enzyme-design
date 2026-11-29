"""Independent movie payload assembly and compatible scene acceptance helpers."""

from __future__ import annotations
import ast
import hashlib
from pathlib import Path
import struct
import subprocess
import numpy as np
from nyl12_covalent.vmd_export_io import record


def sha(path: Path) -> str:
    """Return a streaming payload identity."""
    with path.open("rb") as stream:
        return hashlib.file_digest(stream, "sha256").hexdigest()


def concatenate(
    parts: dict[str, Path], frames: list[dict], output: Path, atoms: int
) -> dict:
    """Copy validated complete DCD frame records in frozen pool order.

    Args:
        parts: Native host payload paths.
        frames: Exact source-host/local-frame order to publish.
        output: New assembled DCD; existing paths fail.
        atoms: Expected physical stripped atom count.

    Returns:
        Per-frame byte identity and corrected header evidence.
    """
    streams = {host: path.open("rb") for host, path in parts.items()}
    offsets = {}
    headers = []
    try:
        for host, stream in streams.items():
            header = record(stream)
            controls = list(struct.unpack("<20i", header[4:]))
            if header[:4] != b"CORD" or not controls[10] or controls[8]:
                raise ValueError("Unsupported native part DCD header")
            title = record(stream)
            if struct.unpack("<i", record(stream))[0] != atoms:
                raise ValueError("Native part atom count differs")
            offsets[host] = stream.tell()
            headers.append((header, title))
        stride = 56 + 3 * (8 + 4 * atoms)
        header = bytearray(headers[0][0])
        controls = list(struct.unpack("<20i", header[4:]))
        controls[0] = len(frames)
        controls[3] = len(frames) * controls[2]
        header[4:] = struct.pack("<20i", *controls)
        with output.open("xb") as out:
            for payload in [header, headers[0][1], struct.pack("<i", atoms)]:
                out.write(
                    struct.pack("<i", len(payload))
                    + payload
                    + struct.pack("<i", len(payload))
                )
            for frame in frames:
                source = streams[frame["host"]]
                source.seek(
                    offsets[frame["host"]] + frame["local_frame0based"] * stride
                )
                raw = source.read(stride)
                if len(raw) != stride:
                    raise ValueError("Truncated native part frame")
                out.write(raw)
                frame["DCD_frame_records_sha256"] = hashlib.sha256(raw).hexdigest()
        with output.open("rb") as stream:
            record(stream)
            record(stream)
            record(stream)
            for frame in frames:
                start = stream.tell()
                cell = np.frombuffer(record(stream), dtype="<f8")
                box = np.r_[cell[[0, 2, 5]], cell[[4, 3, 1]]]
                if not np.allclose(box, frame["periodic_box_A_deg"], atol=5e-5, rtol=0):
                    raise ValueError("Assembled DCD native box mismatch")
                xyz = np.stack(
                    [np.frombuffer(record(stream), dtype="<f4") for _ in range(3)],
                    axis=1,
                )
                if (
                    xyz.shape != (atoms, 3)
                    or not np.isfinite(xyz).all()
                    or np.ptp(xyz, axis=0).max() < 1
                ):
                    raise ValueError("Invalid assembled coordinates")
                stream.seek(start)
                if (
                    hashlib.sha256(stream.read(stride)).hexdigest()
                    != frame["DCD_frame_records_sha256"]
                ):
                    raise ValueError(
                        "Assembled frame changed from validated native export"
                    )
            if stream.read(1):
                raise ValueError("Unexpected assembled DCD bytes")
    finally:
        for stream in streams.values():
            stream.close()
    return dict(
        frames=len(frames),
        atoms=atoms,
        all_native_frame_records_byte_identical=True,
        all_coordinates_finite_nonzero=True,
        all_periodic_boxes_verified=True,
        trajectory_semantics="independent biased histories ordered by frozen pool; no continuous physical timeline",
    )


def compatible_camera(
    text: str, coordinates: np.ndarray, reference: dict
) -> tuple[str, dict]:
    """Use a proper protein camera and catch-based Tcl8.5 scene handling."""
    mapping = {
        old: new for new, old in enumerate(reference["original_atom_ids_1based"])
    }
    roles = {
        name: mapping[old] for name, old in reference["display_roles_1based"].items()
    }
    phe, asn, thr = (coordinates[roles[k]] for k in ["phe_n", "asn_nd2", "og1"])
    x = asn - phe
    x /= np.linalg.norm(x)
    y = (phe + asn) / 2 - thr
    y -= np.dot(y, x) * x
    y /= np.linalg.norm(y)
    rotation = np.vstack((x, y, np.cross(x, y)))
    screen = (coordinates - coordinates[roles["carbon"]]) @ rotation.T
    if not np.isclose(np.linalg.det(rotation), 1) or not (
        screen[roles["og1"], 1] < 0
        and screen[roles["phe_n"], 0] < 0 < screen[roles["asn_nd2"], 0]
        and screen[roles["thr_n"], 0] > 0
    ):
        raise ValueError("Protein camera failed approved screen-position gates")
    matrix = np.eye(4)
    matrix[:3, :3] = rotation
    tcl = (
        "{"
        + " ".join("{" + " ".join(f"{v:.12g}" for v in row) + "}" for row in matrix)
        + "}"
    )
    text = text.replace(
        "molinfo $molid set rotate_matrix [list $identity]",
        f"molinfo $molid set rotate_matrix [list {tcl}]",
    )
    text = text.replace("set molid {}; try {", "set molid {}; set code [catch {")
    text = text.replace(
        "return $molid\n} on error {message options} {",
        "set molid\n} message options]\nif {$code != 0} {",
    )
    text = text.replace(
        " return -options $options $message\n}\n}",
        " return -options $options $message\n}\nreturn $molid\n}",
    )
    if "try {" in text or "} on error" in text:
        raise ValueError("Unconverted Tcl8.6 error handler")
    return text, dict(
        rotation=rotation.tolist(),
        determinant=float(np.linalg.det(rotation)),
        source="single protein-anchored first-frame orientation, no coordinate transformation",
        screen_roles_A={k: screen[index].tolist() for k, index in roles.items()},
    )


def full_tcl(
    bundle: Path, fixture: Path, output: Path, atoms: int, frames: int
) -> None:
    """Execute complete viewer with strict loader stub and explicitly disabled try."""
    tree = ast.parse(fixture.read_text())
    stub = next(
        ast.literal_eval(n.value)
        for n in tree.body
        if isinstance(n, ast.Assign)
        and any(isinstance(t, ast.Name) and t.id == "_VMD_STUB" for t in n.targets)
    )
    stub = stub.replace("return 10", f"return {atoms}").replace(
        "lrepeat 10", f"lrepeat {atoms}"
    )
    stub = stub.replace(
        "set indices {0 1 2 3 4 5 6 7 8 9}",
        "set indices [lseq 0 " + str(atoms - 1) + "]",
    )
    prefix = "proc lseq {a b} {set out {}; for {set i $a} {$i <= $b} {incr i} {lappend out $i}; return $out}\nproc try {args} {error {Tcl8.6 try forbidden}}\n"
    driver = prefix + stub + f"\nset ::mock::frames {frames}\n"
    driver += (
        "if {[catch {source {"
        + str(bundle / "view_path.vmd")
        + "}} message]} {puts stderr $message; exit 1}\nputs FULL_VIEWER_TCL_OK\n"
    )
    script = output.with_suffix(".tcl")
    script.write_text(driver)
    result = subprocess.run(
        ["tclsh", str(script)], capture_output=True, text=True, check=True
    )
    output.write_text(result.stdout + result.stderr)
    if (
        "FULL_VIEWER_TCL_OK" not in result.stdout
        or "NYL12 DISPLAY OK" not in result.stdout
    ):
        raise ValueError("Full viewer failed Tcl display gate")
