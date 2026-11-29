"""Independent harmonic decomposition, HG Cartesian derivative and zero-control tests."""

from __future__ import annotations

import re

import numpy as np
from parmed.amber import Rst7
import pytest

from joint_probe import (
    COEFFICIENTS,
    CENTERS,
    HERE,
    NAMES,
    expected,
    restraint_text,
    zero_restraints,
)
from nyl12_covalent.relay_umbrella_cv import raw_features


def test_three_record_zero_control() -> None:
    """The zero control must remove coefficient50 as well as coefficients25."""
    text = restraint_text()
    assert text.count("&rst") == 3
    assert re.findall(r"\brk2=([^,]+)", text) == ["25", "50", "25"]
    assert re.findall(r"\brk[23]=([^,]+)", zero_restraints(text)) == ["0"] * 6
    with pytest.raises(ValueError, match="six native force coefficients"):
        zero_restraints(text.splitlines()[0])


@pytest.mark.parametrize("label", ["original", "late"])
def test_harmonic_decomposition_and_hg_gradient(label: str) -> None:
    """Both proton states must satisfy scalar3Denergy and Cartesian FD references."""
    seed = Rst7.open(str(HERE / "inputs" / label / "restart.ncrst"))
    xyz = np.asarray(seed.coordinates).reshape(-1, 3)
    raw = raw_features(xyz)
    direct = sum(
        k * (raw[n] - c) ** 2
        for n, c, k in zip(NAMES, CENTERS, COEFFICIENTS, strict=True)
    )
    energy, gradient = expected(xyz, np.asarray(seed.box))
    assert energy == pytest.approx(direct, abs=1e-9)
    step = 1e-6
    for atom in (13916, 13917, 13905, 19929, 19916):
        for axis in range(3):
            plus, minus = xyz.copy(), xyz.copy()
            plus[atom - 1, axis] += step
            minus[atom - 1, axis] -= step
            ep = sum(
                k * (raw_features(plus)[n] - c) ** 2
                for n, c, k in zip(NAMES, CENTERS, COEFFICIENTS, strict=True)
            )
            em = sum(
                k * (raw_features(minus)[n] - c) ** 2
                for n, c, k in zip(NAMES, CENTERS, COEFFICIENTS, strict=True)
            )
            assert gradient[atom - 1, axis] == pytest.approx(
                (ep - em) / (2 * step), abs=3e-6
            )
    np.testing.assert_allclose(gradient.sum(axis=0), 0, atol=1e-10)
