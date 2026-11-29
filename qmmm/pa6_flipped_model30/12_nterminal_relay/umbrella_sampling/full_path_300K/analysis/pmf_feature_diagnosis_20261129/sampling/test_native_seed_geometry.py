"""Check physical seed CVs against a known geometry and triclinic image shift."""

import numpy as np
import pytest
from parmed import unit
from parmed.geometry import box_lengths_and_angles_to_vectors

from export_native_seeds import ROLE, measure


def test_known_geometry_and_periodic_image() -> None:
    """A full lattice translation leaves all mapped physical CVs unchanged."""
    coords = np.zeros((104922, 3))
    xyz = dict(
        C=[1, 0, 0],
        OG=[0, 0, 0],
        HG=[0, 1, 0],
        NT=[0, 2, 0],
        NL=[2, 0, 0],
        H1=[0, 3, 0],
        H2=[0, 2, 1],
    )
    for role, values in xyz.items():
        coords[ROLE[role][0] - 1] = values
    box = np.array([110, 110, 110, 109.471219, 109.471219, 109.471219])
    values, contacts = measure(coords, box)
    assert np.allclose(values, [0, 0, 1 - np.sqrt(5)])
    assert contacts["NT_H1"] == 1
    vectors = box_lengths_and_angles_to_vectors(*box).value_in_unit(unit.angstroms)
    coords[ROLE["NL"][0] - 1] += vectors[1]
    assert np.allclose(measure(coords, box)[0], values)


def test_invalid_geometry_fails() -> None:
    """Malformed sizes, cells and nonfinite payloads fail rather than default."""
    coords = np.zeros((104922, 3))
    with pytest.raises(ValueError, match="dimensions"):
        measure(coords[:4], np.ones(6))
    with pytest.raises(ValueError, match="periodic cell"):
        measure(coords, np.array([10, 10, 10, 0, 90, 90]))
    coords[0, 0] = np.nan
    with pytest.raises(ValueError, match="Nonfinite"):
        measure(coords, np.array([10, 10, 10, 90, 90, 90]))
