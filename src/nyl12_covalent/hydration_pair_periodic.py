"""Validated triclinic imager extracted unchanged from design_md_geometry.

Kept isolated to avoid importing unrelated design-analysis scripts in native workers.
"""

from __future__ import annotations

import itertools

import numpy as np
from parmed import unit
from parmed.geometry import box_lengths_and_angles_to_vectors


def image_near(points: np.ndarray, origin: np.ndarray, box: np.ndarray) -> np.ndarray:
    """Image points near an origin in a periodic triclinic cell.

    Args:
        points: Cartesian point array of shape N by 3.
        origin: Cartesian reference position.
        box: Six cell lengths and angles.

    Returns:
        Minimum-image Cartesian points near the reference.
    """
    if box.shape != (6,) or not np.isfinite(box).all() or (box <= 0).any():
        raise ValueError("Invalid periodic box")
    cell = np.asarray(
        box_lengths_and_angles_to_vectors(*box).value_in_unit(unit.angstrom)
    )
    frac = (points - origin) @ np.linalg.inv(cell)
    frac -= np.round(frac)
    offsets = np.array(list(itertools.product((-1, 0, 1), repeat=3)))
    candidates = (frac[:, None, :] + offsets[None, :, :]) @ cell
    norms = np.sum(candidates * candidates, axis=2)
    return origin + candidates[np.arange(len(points)), np.argmin(norms, axis=1)]
