"""Exercise physical DCD decoding using independently specified five-atom geometry."""

from __future__ import annotations
from pathlib import Path
import struct
import numpy as np
import pytest
from ordering import decoded_features, projected_s

PHYSICAL_IDS = [13905, 13916, 13917, 19916, 19929]
COORDINATES = np.array(
    [[0, 0, 0], [1, 0, 0], [0, 1, 0], [1, 0, 1], [1, 2, 1]],
    dtype=np.float32,
)


def _record(payload: bytes) -> bytes:
    """Encode one independently constructed little-endian Fortran record."""
    marker = struct.pack("<i", len(payload))
    return marker + payload + marker


def _write_dcd(
    path: Path,
    *,
    cosine_angles: bool = False,
    atoms: int = 5,
    periodic: int = 1,
    fixed: int = 0,
    nonfinite: bool = False,
    trailing: bool = False,
) -> None:
    """Write two five-atom physical fixtures with orthogonal20Angstrom cells."""
    controls = [0] * 20
    controls[0], controls[8], controls[10] = 2, fixed, periodic
    angle = 0.0 if cosine_angles else 90.0
    cell = np.array([20, angle, 20, angle, angle, 20], dtype="<f8")
    second = COORDINATES.copy()
    second[:, 0] = (second[:, 0] + 19) % 20
    frames = [COORDINATES.copy(), second]
    if nonfinite:
        frames[0][0, 0] = np.nan
    with path.open("wb") as stream:
        stream.write(_record(b"CORD" + struct.pack("<20i", *controls)))
        stream.write(
            _record(struct.pack("<i", 1) + b"Synthetic physical fixture".ljust(80))
        )
        stream.write(_record(struct.pack("<i", atoms)))
        for xyz in frames:
            stream.write(_record(cell.tobytes()))
            for axis in range(3):
                stream.write(_record(xyz[:, axis].astype("<f4").tobytes()))
        if trailing:
            stream.write(_record(b"unexpected extra record"))


@pytest.mark.parametrize("cosine_angles", [False, True])
def test_physical_decoder_known_geometry_and_periodic_images(
    tmp_path: Path, cosine_angles: bool
) -> None:
    """Hand-known distances survive either angle encoding and boundary wrapping."""
    path = tmp_path / "physical.dcd"
    _write_dcd(path, cosine_angles=cosine_angles)
    observed = decoded_features(path, PHYSICAL_IDS)
    # d(C,Nleave)-d(C,OG)=2-1; d(OG,H)-d(Nalpha,H)=sqrt2-1;
    # d(Nalpha,H)-d(Nleave,H)=1-sqrt3, independently from coordinates above.
    expected = np.array([1.0, np.sqrt(2) - 1, 1 - np.sqrt(3)])
    assert observed.shape == (2, 3)
    np.testing.assert_allclose(observed, np.tile(expected, (2, 1)), atol=1e-12)


@pytest.mark.parametrize("options", [{"atoms": 6}, {"periodic": 0}, {"fixed": 1}])
def test_decoder_rejects_unsupported_native_layout(
    tmp_path: Path, options: dict[str, int]
) -> None:
    """Wrong physical atom counts and unsupported headers fail explicitly."""
    path = tmp_path / "invalid_layout.dcd"
    _write_dcd(path, **options)
    with pytest.raises(ValueError, match="Unsupported physical DCD layout"):
        decoded_features(path, PHYSICAL_IDS)


@pytest.mark.parametrize(
    ("options", "message"),
    [
        ({"trailing": True}, "Unexpected trailing DCD records"),
        ({"nonfinite": True}, "Coordinates must be finite"),
    ],
)
def test_decoder_rejects_trailing_records_and_nonfinite_coordinates(
    tmp_path: Path, options: dict[str, bool], message: str
) -> None:
    """Corrupt payloads cannot become plausible projected progress values."""
    path = tmp_path / "invalid_payload.dcd"
    _write_dcd(path, **options)
    with pytest.raises(ValueError, match=message):
        decoded_features(path, PHYSICAL_IDS)


def test_projection_preserves_straight_path_fraction_and_terminal_extension() -> None:
    """Equal-Angstrom hard projection retains transverse and endpoint behavior."""
    config = {"path_3cv_A": [[0, 0, 0], [2, 0, 0]]}
    q = np.array([[0, 3, 0], [1, 2, 0], [2, -1, 0], [-1, 0, 0], [3, 0, 0]])
    np.testing.assert_allclose(projected_s(q, config), [0, 0.5, 1, -0.5, 1.5])
