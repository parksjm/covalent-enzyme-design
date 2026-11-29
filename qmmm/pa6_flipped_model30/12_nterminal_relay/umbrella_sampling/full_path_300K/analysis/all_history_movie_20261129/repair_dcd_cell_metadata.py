"""Repair only a proven cpptraj legacy cell layout, preserving all other DCD bytes."""

from __future__ import annotations

from collections.abc import Callable, Sequence
import hashlib
import math
from pathlib import Path
import struct
from typing import BinaryIO, Any


def verify_noncell_bytes(
    original: Path, derived: Path, ranges: Sequence[tuple[int, int]]
) -> str:
    """Require byte identity everywhere except declared unit-cell payloads.

    Args:
        original: Immutable exporter DCD.
        derived: New cell-layout-only derivative.
        ranges: Ordered byte offsets and lengths of unit-cell payloads.

    Returns:
        SHA256 of the identical noncell byte stream.
    """
    if original.stat().st_size != derived.stat().st_size:
        raise ValueError("DCD size changed")
    digest = hashlib.sha256()
    with original.open("rb") as first, derived.open("rb") as second:
        previous = 0
        for offset, size in [*ranges, (original.stat().st_size, 0)]:
            if offset < previous or size not in (0, 48):
                raise ValueError("Invalid cell byte range")
            remaining = offset - previous
            while remaining:
                count = min(remaining, 1024 * 1024)
                a = first.read(count)
                b = second.read(count)
                if len(a) != count or a != b:
                    raise ValueError("Noncell DCD bytes changed")
                digest.update(a)
                remaining -= count
            first.seek(size, 1)
            second.seek(size, 1)
            previous = offset + size
    return digest.hexdigest()


def repair_cell_metadata(
    original: Path,
    derived: Path,
    boxes: Sequence[Sequence[float]],
    read_record: Callable[[BinaryIO], bytes],
) -> dict[str, Any]:
    """Write VMD/NAMD cell order from each source box without rewriting coordinates.

    Args:
        original: Immutable cpptraj DCD with proven length/angle-order cell data.
        derived: New output path; existing paths are rejected.
        boxes: Actual source NetCDF A,B,C,alpha,beta,gamma boxes in frame order.
        read_record: Existing validated repository Fortran-record reader.

    Returns:
        Original/derived hashes, cell offsets and noncell byte-identity proof.
    """
    if original.resolve() == derived.resolve():
        raise ValueError("Original DCD must remain immutable")
    ranges = []
    with original.open("rb") as source, derived.open("xb") as target:

        def transfer() -> bytes:
            start = source.tell()
            payload = read_record(source)
            end = source.tell()
            source.seek(start)
            target.write(source.read(end - start))
            return payload

        header = transfer()
        if len(header) != 84 or header[:4] != b"CORD":
            raise ValueError("Unsupported DCD header")
        controls = struct.unpack("<20i", header[4:])
        if controls[0] != len(boxes) or not controls[10] or controls[8]:
            raise ValueError("DCD frame/box/fixed-atom layout differs")
        transfer()
        atoms = struct.unpack("<i", transfer())[0]
        for box in boxes:
            start = source.tell()
            cell = read_record(source)
            if len(cell) != 48 or len(box) != 6:
                raise ValueError("Expected48-byte cell and six source box values")
            legacy = struct.unpack("<6d", cell)
            if not all(
                math.isfinite(float(v))
                and math.isclose(a, float(v), rel_tol=0, abs_tol=1e-8)
                for a, v in zip(legacy, box, strict=True)
            ):
                raise ValueError("Legacy cell layout not proven against source box")
            a, b, c, alpha, beta, gamma = map(float, box)
            target.write(
                struct.pack("<i", 48)
                + struct.pack("<6d", a, gamma, b, beta, alpha, c)
                + struct.pack("<i", 48)
            )
            ranges.append((start + 4, 48))
            for _ in range(3):
                if len(transfer()) != atoms * 4:
                    raise ValueError("Unsupported coordinate payload")
        if source.read(1):
            raise ValueError("Unexpected extra DCD data")
    unchanged = verify_noncell_bytes(original, derived, ranges)

    def sha(path: Path) -> str:
        h = hashlib.sha256()
        with path.open("rb") as f:
            for chunk in iter(lambda: f.read(1024 * 1024), b""):
                h.update(chunk)
        return h.hexdigest()

    return {
        "original_DCD_sha256": sha(original),
        "derived_DCD_sha256": sha(derived),
        "frames": len(boxes),
        "original_cell_layout": "A,B,C,alpha,beta,gamma; proven for every source frame",
        "derived_cell_layout": "A,gamma,B,beta,alpha,C (VMD/NAMD)",
        "header_title_count_coordinate_and_record_marker_bytes_unchanged": True,
        "unchanged_noncell_bytes_sha256": unchanged,
        "allowed_changed_byte_ranges": [{"offset": o, "length": n} for o, n in ranges],
        "changed_byte_class": "48-byte unit-cell payloads only; no coordinate transformations",
    }
