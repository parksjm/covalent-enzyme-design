"""Decode native movie CVs and stably order snapshots on the frozen PMF axis."""

from __future__ import annotations
from pathlib import Path
import struct
import numpy as np
from nyl12_covalent.relay_umbrella_cv import (
    DistanceDifference,
    FEATURES,
    RAW_FEATURE_NAMES,
)
from nyl12_covalent.relay_umbrella_projection import project_path
from nyl12_covalent.vmd_export_io import record


def decoded_features(path: Path, kept_original_ids: list[int]) -> np.ndarray:
    """Recompute all three physical minimum-image CVs from every DCD frame.

    Args:
        path: Verified physical DCD with VMD/NAMD box ordering.
        kept_original_ids: Original one-based topology atom IDs in DCD order.

    Returns:
        Float64 q_acyl,q_act,q_del coordinates in Angstrom for every frame.
    """
    mapping = {old: index + 1 for index, old in enumerate(kept_original_ids)}
    features = [
        DistanceDifference(name, tuple(mapping[i] for i in FEATURES[name].atom_ids))
        for name in RAW_FEATURE_NAMES
    ]
    values = []
    with path.open("rb") as stream:
        controls = struct.unpack("<20i", record(stream)[4:])
        record(stream)
        atoms = struct.unpack("<i", record(stream))[0]
        if atoms != len(kept_original_ids) or not controls[10] or controls[8]:
            raise ValueError("Unsupported physical DCD layout")
        for _ in range(controls[0]):
            cell = np.frombuffer(record(stream), dtype="<f8")
            angles = cell[[4, 3, 1]].copy()
            if np.all(np.abs(angles) <= 1):
                angles = np.degrees(np.arccos(angles))
            box = np.r_[cell[[0, 2, 5]], angles]
            xyz = np.stack(
                [np.frombuffer(record(stream), dtype="<f4") for _ in range(3)], axis=1
            ).astype(float)
            values.append([feature.value(xyz, box) for feature in features])
        if stream.read(1):
            raise ValueError("Unexpected trailing DCD records")
    result = np.asarray(values, float)
    if not np.isfinite(result).all():
        raise ValueError("Nonfinite decoded physical CV")
    return result


def stable_order(values: np.ndarray) -> np.ndarray:
    """Return a bijective global actual-s permutation with original-order ties."""
    values = np.asarray(values, float)
    if values.ndim != 1 or len(values) == 0 or not np.isfinite(values).all():
        raise ValueError("Actual projected s must be a nonempty finite vector")
    order = np.argsort(values, kind="stable")
    if not np.array_equal(np.sort(order), np.arange(len(values))) or np.any(
        np.diff(values[order]) < 0
    ):
        raise ValueError("Actual-s ordering is not a monotone bijection")
    ties = np.flatnonzero(np.diff(values[order]) == 0)
    if np.any(order[ties] >= order[ties + 1]):
        raise ValueError("Equal-s snapshots lost stable original order")
    return order


def projected_s(q: np.ndarray, config: dict) -> np.ndarray:
    """Use the unchanged hard PMF equal-Angstrom reference-polyline coordinate."""
    return project_path(q, np.asarray(config["path_3cv_A"], float))["s"]
