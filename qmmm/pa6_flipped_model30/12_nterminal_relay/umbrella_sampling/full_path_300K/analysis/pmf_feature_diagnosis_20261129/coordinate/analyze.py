"""Diagnose frozen PMF features without refitting weights or smoothing densities."""

from __future__ import annotations

import argparse
import hashlib
import json
import logging
from pathlib import Path

import numpy as np

from geometry import (
    KT,
    corner_geometry,
    feature_contrast,
    histogram,
    normalized_weights,
    summarize_support,
    weighted_quantiles,
)
from source.projection_fixed import smooth_progress, uniform_nodes
from source.projection_native import project_path

LOGGER = logging.getLogger(__name__)
HERE = Path(__file__).resolve().parent
FROZEN = HERE.parents[1] / "refresh_20261129"


def clean(value: object) -> object:
    """Convert NumPy arrays and nonfinite floats to strict JSON values.

    Args:
        value: Nested diagnostic result.

    Returns:
        JSON-safe nested object.
    """
    if isinstance(value, np.ndarray):
        return clean(value.tolist())
    if isinstance(value, dict):
        return {k: clean(v) for k, v in value.items()}
    if isinstance(value, (list, tuple)):
        return [clean(v) for v in value]
    if isinstance(value, float) and not np.isfinite(value):
        return None
    return value


def main() -> None:
    """Execute the predeclared fixed-coordinate analysis and save derived results."""
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--es-mask", type=Path, required=True)
    args = parser.parse_args()
    config = json.loads((FROZEN / "analysis_request.json").read_text())["config"]
    native = json.loads((FROZEN / "point.json").read_text())["projections"]
    bootstrap = json.loads((FROZEN / "bootstrap_100frames.json").read_text())
    states_meta = json.loads((FROZEN / "sources.json").read_text())["states"]
    cached = np.load(FROZEN / "weights.npz")
    q, counts = cached["q"], cached["counts"]
    weights = normalized_weights(cached["logweights"])
    labels = [state["state_id"] for state in states_meta]
    state_index = np.repeat(np.arange(len(counts)), counts)
    path = np.array(config["path_3cv_A"])
    projected = project_path(q, path)
    hard = projected["s"]
    nodes, length = uniform_nodes(path, 153)
    bgp, gradients = [], []
    for start in range(0, len(q), 2000):
        s, grad = smooth_progress(q[start : start + 2000], nodes, 56.36835607868901)
        bgp.append(s)
        gradients.append(grad)
    bgp = np.concatenate(bgp)
    gradient_norm = np.linalg.norm(np.concatenate(gradients), axis=1)
    arc, angles = corner_geometry(path)
    mask_file = np.load(args.es_mask)
    es_mask = mask_file["ES_contact"]
    if es_mask.dtype != bool or es_mask.shape != hard.shape or not es_mask.any():
        raise ValueError("A frame-aligned, nonempty boolean E-S mask is required")
    es_mass = float(weights[es_mask].sum())
    results = {
        "frames": len(q),
        "states": len(counts),
        "path_length_A": length,
        "temperature_K": 300,
        "es_mask_file": str(args.es_mask.resolve()),
        "es_mask_sha256": hashlib.sha256(args.es_mask.read_bytes()).hexdigest(),
        "es_mass": es_mass,
        "common_reference": "F_C=-kT ln[p_C(s)*0.025/P_ES]; same contact/proton E-S mask for every coordinate; density heights still coordinate-dependent",
        "bootstrap_scope": bootstrap["hard"]["scope"],
    }
    corners = []
    corner_frames = np.zeros(len(q), bool)
    for i in range(1, len(path) - 1):
        exact = abs(hard - arc[i]) < 1e-12
        corner_frames |= exact
        local = abs(hard - arc[i]) < 0.0125
        summary = summarize_support(exact, weights, state_index, labels)
        corners.append(
            dict(
                node=i,
                s=float(arc[i]),
                turn_degrees=float(angles[i]),
                **summary,
                fraction_of_local_mass=float(
                    weights[exact].sum() / weights[local].sum()
                )
                if local.any()
                else None,
            )
        )
    results["corners"] = corners
    results["endpoint_validation"] = {
        "reference_node_bgp": smooth_progress(path[[0, -1]], nodes, 56.36835607868901)[
            0
        ],
        "hard_range": [float(hard.min()), float(hard.max())],
        "bgp_range": [float(bgp.min()), float(bgp.max())],
        "hard_outside_01_mass": float(weights[(hard < 0) | (hard > 1)].sum()),
        "note": "BGP is bounded and compresses endpoint fluctuations; no endpoint recalibration was performed",
    }
    profiles, all_support, sensitivities, contrasts = {}, {}, {}, {}
    for name, values in [("hard", hard), ("BGP", bgp)]:
        edges = (
            np.array(config["s_bin_edges"]) if name == "hard" else np.linspace(0, 1, 41)
        )
        hist = histogram(values, weights, edges, 0.0125)
        expected = np.array(native[name]["pmf"], float)
        delta = float(np.nanmax(abs(hist["pmf"] - expected)))
        if delta > 1e-8:
            raise ValueError(f"Frozen {name} profile failed reproduction: {delta}")
        common = np.full(len(hist["mass"]), np.nan)
        occupied = hist["mass"] > 0
        common[occupied] = -KT * np.log(
            hist["mass"][occupied] / np.diff(edges)[occupied] * 0.025 / es_mass
        )
        hist["common_es_pmf"] = common
        hist["lower_95"] = bootstrap[name]["lower_95"]
        hist["upper_95"] = bootstrap[name]["upper_95"]
        hist["reproduction_max_abs_error"] = delta
        profiles[name] = hist
        support = []
        for lo, hi in zip(edges[:-1], edges[1:], strict=True):
            mask = (values >= lo) & (values < hi)
            item = summarize_support(mask, weights, state_index, labels)
            item.update(center=float((lo + hi) / 2))
            if mask.any():
                item.update(
                    transverse_A_p10_p50_p90=weighted_quantiles(
                        projected["transverse_A"][mask], weights[mask]
                    ),
                    ambiguity_margin_A_p10_p50_p90=weighted_quantiles(
                        projected["ambiguity_margin_A"][mask], weights[mask]
                    ),
                    ambiguity_below_002A_fraction=float(
                        weights[mask & (projected["ambiguity_margin_A"] < 0.02)].sum()
                        / weights[mask].sum()
                    ),
                    exact_corner_fraction=float(
                        weights[mask & corner_frames].sum() / weights[mask].sum()
                    ),
                    bgp_gradient_per_A_p10_p50_p90=weighted_quantiles(
                        gradient_norm[mask], weights[mask]
                    ),
                )
            support.append(item)
        all_support[name] = support
        sensitivities[name] = []
        for width in (0.0125, 0.025, 0.05):
            for shift_fraction in (0.0, 0.5):
                shift = width * shift_fraction
                diagnostic = histogram(
                    values, weights, np.arange(-0.25 + shift, 1.3, width), 0.0125
                )
                sensitivities[name].append(dict(width=width, shift=shift, **diagnostic))
        centers = hist["centers"]
        contrasts[name] = {}
        for feature, peak, left, right in [
            ("early", 0.1125, 0.0375, 0.1625),
            ("mid", 0.5375, 0.5125, 0.5875),
        ]:
            point = feature_contrast(centers, hist["pmf"], peak, left, right)
            interval = feature_contrast(
                centers,
                np.array(bootstrap[name]["replicates_pmf"], float),
                peak,
                left,
                right,
            )
            contrasts[name][feature] = {**point, **interval}
    transitions = []
    for state, (start, stop) in enumerate(
        zip(np.r_[0, np.cumsum(counts)[:-1]], np.cumsum(counts), strict=True)
    ):
        local = projected["segment"][start:stop]
        jump = np.abs(np.diff(local))
        for lo, hi in [(0, 0.3), (0.5, 0.6)]:
            select = (hard[start : stop - 1] >= lo) & (hard[start : stop - 1] < hi)
            if select.any():
                transitions.append(
                    dict(
                        state_id=labels[state],
                        region=[lo, hi],
                        adjacent_frame_pairs=int(select.sum()),
                        segment_switch_fraction=float(np.mean(jump[select] > 0)),
                        nonadjacent_segment_jump_fraction=float(
                            np.mean(jump[select] > 1)
                        ),
                    )
                )
    results.update(
        profiles=profiles,
        fixed_feature_contrasts=contrasts,
        uncertainties="Existing paired 200-refit within-history 5 ps block-bootstrap only; no new refits. Shifted/rebinned curves are point diagnostics without attached intervals.",
    )
    for name, payload in [
        ("results.json", results),
        ("support_by_bin.json", all_support),
        ("fixed_grid_sensitivity.json", sensitivities),
        ("segment_transitions.json", transitions),
    ]:
        (HERE / name).write_text(
            json.dumps(clean(payload), indent=2, allow_nan=False) + "\n"
        )
    np.savez_compressed(
        HERE / "projected_frames.npz",
        hard=hard,
        BGP=bgp,
        weights=weights,
        state_index=state_index,
        corner=corner_frames,
        gradient_norm=gradient_norm,
        es_mask=es_mask,
        **{k: v for k, v in projected.items() if k != "s"},
    )
    LOGGER.info(
        "Reproduced both frozen profiles; saved %d frames and %d corner diagnostics",
        len(q),
        len(corners),
    )


if __name__ == "__main__":
    logging.basicConfig(level=logging.INFO, format="%(levelname)s %(message)s")
    main()
