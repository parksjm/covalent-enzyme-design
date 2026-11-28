"""Reject exported coordinate corruption and scientific provenance mismatches."""

import numpy as np
import pytest
from restart_checks import check_frame


def frame() -> tuple[np.ndarray, np.ndarray]:
    """Provide a mapped periodic fixture with independently calculable CVs."""
    xyz = np.zeros((19929, 3))
    for atom, x in [(19916, 0), (19929, 2), (13916, 3), (13917, 4), (13905, 6)]:
        xyz[atom - 1, 0] = x
    return xyz, np.array([40.0, 40.0, 40.0, 90.0, 90.0, 90.0])


def test_five_primitive_distances_and_cvs() -> None:
    """Recover five distinct primitive distances and the three native CVs."""
    xyz, box = frame()
    result = check_frame(
        xyz, box, xyz.copy(), box.copy(), [-1.0, -1.0, 0.0], 15.05, 15.05
    )
    assert result["five_distances_A"] == pytest.approx(
        dict(C_N=2, C_OG1=3, OG1_HG1=1, Nalpha_HG1=2, Nleave_HG1=2)
    )
    assert result["max_CV_error_A"] < 1e-12


@pytest.mark.parametrize("failure", ["coordinate", "cell", "time", "cv"])
def test_reject_scientific_provenance_mismatch(failure: str) -> None:
    """Fail on a corrupted restart, cell, native timestamp, or feature mapping."""
    xyz, box = frame()
    source, cell, q, stamp = xyz.copy(), box.copy(), [-1.0, -1.0, 0.0], 15.05
    if failure == "coordinate":
        source[0, 0] += 0.001
    elif failure == "cell":
        cell[0] += 0.001
    elif failure == "time":
        stamp += 0.05
    elif failure == "cv":
        q[1] += 0.01
    with pytest.raises(ValueError):
        check_frame(xyz, box, source, cell, q, 15.05, stamp)
