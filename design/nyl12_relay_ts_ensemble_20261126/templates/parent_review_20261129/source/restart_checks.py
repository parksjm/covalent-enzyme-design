"""Selected restart checks against exact physical source coordinates and CSVs."""

from __future__ import annotations

import numpy as np

from nyl12_covalent.neb_umbrella_observables import _distances
from nyl12_covalent.relay_umbrella_cv import RAW_FEATURE_NAMES, raw_features

PAIRS = {
    "C_N": (19916, 19929),
    "C_OG1": (19916, 13916),
    "OG1_HG1": (13916, 13917),
    "Nalpha_HG1": (13905, 13917),
    "Nleave_HG1": (19929, 13917),
}


def check_frame(
    xyz: np.ndarray,
    box: np.ndarray,
    source_xyz: np.ndarray,
    source_box: np.ndarray,
    native_q: list[float],
    source_time: float,
    native_time: float,
) -> dict:
    """Require exact restart identity and native time/CV agreement.

    Args:
        xyz: Reread exported full restart Cartesian coordinates.
        box: Reread exported periodic cell.
        source_xyz: Exact extracted native full source frame.
        source_box: Exact native source cell.
        native_q: Accepted source CSV acyl/activation/delivery coordinates.
        source_time: Extracted native NC time.
        native_time: Source CSV time.

    Returns:
        Five minimum-image distances and independently evaluated three CVs.
    """
    if not np.array_equal(xyz, source_xyz) or not np.array_equal(box, source_box):
        raise ValueError("Exported restart differs from exact native source")
    if abs(source_time - native_time) > 1e-4:
        raise ValueError("Native source NC/CSV time mismatch")
    values = raw_features(xyz, box)
    q = [values[k] for k in RAW_FEATURE_NAMES]
    if not np.allclose(q, native_q, atol=1e-6, rtol=0):
        raise ValueError("Reread restart/native CSV 3CV mismatch")
    distances = {
        k: float(_distances(xyz, [a], [b], box)[0, 0]) for k, (a, b) in PAIRS.items()
    }
    return dict(
        five_distances_A=distances,
        q3cv_A=q,
        max_CV_error_A=float(np.max(np.abs(np.asarray(q) - native_q))),
        native_time_ps=native_time,
        exact_restart_source_coordinate_identity=True,
    )
