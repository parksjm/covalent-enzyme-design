"""Three predeclared full-MBAR initialization sensitivity fits, never selection."""

from __future__ import annotations

import hashlib
import json
import logging
from pathlib import Path

import numpy as np

from geometry import KT, feature_contrast, histogram, normalized_weights
from nyl12_covalent.relay_pooled_estimator import evaluate, fit_logweights
from nyl12_covalent.relay_umbrella_cv import RelayBiasWindow, cross_bias_energies
from selection import CASES, select_frames

HERE = Path(__file__).resolve().parent
FROZEN = HERE.parents[2] / "refresh_20261129"
SAMPLING = HERE.parents[1] / "sampling"
LOG = logging.getLogger(__name__)


def json_safe(value: object) -> object:
    """Convert arrays and unsupported floating cells to strict JSON values.

    Args:
        value: Nested numerical result.

    Returns:
        JSON-safe nested result preserving null unsupported cells.
    """
    if isinstance(value, np.ndarray):
        return json_safe(value.tolist())
    if isinstance(value, dict):
        return {key: json_safe(v) for key, v in value.items()}
    if isinstance(value, (tuple, list)):
        return [json_safe(v) for v in value]
    if isinstance(value, (float, np.floating)) and not np.isfinite(value):
        return None
    if isinstance(value, np.generic):
        return value.item()
    return value


def write(path: Path, value: object) -> None:
    """Persist a strict JSON result without hiding unsupported numeric cells.

    Args:
        path: Output filename.
        value: Nested result to retain.
    """
    path.write_text(json.dumps(json_safe(value), indent=2, allow_nan=False) + "\n")


def summarize(
    lw: np.ndarray,
    indices: np.ndarray,
    q: np.ndarray,
    es: np.ndarray,
    projections: dict,
) -> dict:
    """Apply the same frozen reporting maps to one global fit.

    Args:
        lw: Selected globally fitted log probabilities.
        indices: Original dataset frame indices.
        q: Full frozen physical coordinates.
        es: Original frame-aligned operational E-S mask.
        projections: Exact unchanged full hard/BGP coordinate definitions.

    Returns:
        Native-reference PMFs, fixed contrasts, and common-mask physical marginal.
    """
    estimates = evaluate(lw, projections, indices)
    for name, values in estimates.items():
        edges = projections[name]["edges"]
        centers = (edges[:-1] + edges[1:]) / 2
        pmf = np.array(values["pmf"], float)
        values["centers"] = centers
        values["fixed_contrasts"] = {
            label: feature_contrast(centers, pmf, peak, left, right)
            for label, peak, left, right in [
                ("early", 0.1125, 0.0375, 0.1625),
                ("mid", 0.5375, 0.5125, 0.5875),
            ]
        }
        fixed = int(np.argmin(abs(centers - 0.6875)))
        values["fixed_s_06875_free_energy_kcal_mol"] = float(pmf[fixed])
        region = (centers >= 0) & (centers <= 1) & np.isfinite(pmf)
        peak = np.flatnonzero(region)[np.argmax(pmf[region])]
        values["descriptive_0to1_maximum"] = {
            "s": float(centers[peak]),
            "free_energy_kcal_mol": float(pmf[peak]),
        }
    weights = normalized_weights(lw)
    es_mass = float(weights[es[indices]].sum())
    if es_mass <= 0:
        raise ValueError("Missing chemical E-S reference support")
    acyl_edges = np.round(np.arange(-3, 2.20001, 0.1), 8)
    acyl = histogram(q[indices, 0], weights, acyl_edges, -1.65)
    common = np.full(len(acyl["mass"]), np.nan)
    good = acyl["mass"] > 0
    common[good] = -KT * np.log(acyl["mass"][good] / es_mass)
    acyl["common_ES_free_energy_kcal_mol"] = common
    acyl["ES_mass"] = es_mass
    acyl["reference"] = "-kTln[P(.10A acyl bin)/P_ES]; no uncertainty interval"
    return dict(projections=estimates, physical_qacyl=acyl)


def main() -> None:
    """Fit the three guarded selections serially with exact bias/state lineage."""
    manifest = json.loads((HERE / "source_manifest.json").read_text())
    if any(
        hashlib.sha256(Path(name).read_bytes()).hexdigest() != sha
        for name, sha in manifest.items()
    ):
        raise ValueError("Pinned source/input hash mismatch")
    cached = np.load(FROZEN / "weights.npz")
    q, counts = cached["q"], cached["counts"]
    metadata = json.loads((FROZEN / "sources.json").read_text())
    states = metadata["states"]
    labels = [s["state_id"] for s in states]
    config = json.loads((FROZEN / "analysis_request.json").read_text())["config"]
    exact = np.load(HERE.parent / "projected_frames.npz")
    es = np.load(SAMPLING / "chemical_masks.npz")["ES_contact"]
    if len(q) != len(exact["hard"]) or len(q) != len(es):
        raise ValueError("Frame alignment mismatch")
    projections = {}
    for name in ("hard", "BGP"):
        edges = (
            np.array(config["s_bin_edges"]) if name == "hard" else np.linspace(0, 1, 41)
        )
        reference = int(np.argmin(abs((edges[:-1] + edges[1:]) / 2 - 0.0125)))
        projections[name] = dict(
            values=exact[name],
            edges=edges,
            mask=np.ones(len(q), bool),
            reference=reference,
        )
    full_indices = np.arange(len(q))
    baseline = summarize(cached["logweights"], full_indices, q, es, projections)
    primary = json.loads((FROZEN / "point.json").read_text())["projections"]
    errors = {
        name: float(
            np.nanmax(
                abs(
                    np.array(baseline["projections"][name]["pmf"], float)
                    - np.array(primary[name]["pmf"], float)
                )
            )
        )
        for name in projections
    }
    if max(errors.values()) > 1e-8:
        raise ValueError("Full frozen baseline reproduction failed")
    for label in CASES["trim_main_first35ps"]:
        state = states[labels.index(label)]
        stat = state["window_statistics"]
        if (
            state["retained_frames"] != 1900
            or abs(stat["selected_start_ps"] - 5.05) > 1e-8
            or abs(stat["frame_interval_ps"] - 0.05) > 1e-8
        ):
            raise ValueError(
                "The600-frame trim does not mean first35ps for this dataset"
            )
    windows = [RelayBiasWindow(**s["bias"]) for s in states]
    features = {name: q[:, i] for i, name in enumerate(("q_acyl", "q_act", "q_del"))}
    reduced = cross_bias_energies(features, windows) / KT
    write(HERE / "baseline.json", dict(reproduction_errors=errors, **baseline))
    results = {}
    for case in CASES:
        case_dir = HERE / case
        case_dir.mkdir(exist_ok=False)
        indices, active, selected_counts = select_frames(labels, counts, case)
        selected_labels = [labels[i] for i in active]
        LOG.info("Fitting%s: %dhistories/%dframes", case, len(active), len(indices))
        selection = dict(
            case=case,
            target_labels=CASES[case],
            active_state_labels=selected_labels,
            original_state_rows=active,
            selected_counts=selected_counts,
            frames=len(indices),
            removed_frames=len(q) - len(indices),
            zero_count_rows=False,
            trim_scope="Only main A026/A028 retained5.05..35.00ps removed;35.05..100ps retained"
            if case == "trim_main_first35ps"
            else "Only the two exact named histories removed",
        )
        write(case_dir / "selection.json", selection)
        lw, fit = fit_logweights(reduced[np.ix_(active, indices)], selected_counts)
        estimate = summarize(lw, indices, q, es, projections)
        changes = {}
        for name in projections:
            current = estimate["projections"][name]
            original = baseline["projections"][name]
            changes[name] = dict(
                fixed_s_06875_delta_kcal_mol=current[
                    "fixed_s_06875_free_energy_kcal_mol"
                ]
                - original["fixed_s_06875_free_energy_kcal_mol"],
                contrast_deltas={
                    label: current["fixed_contrasts"][label]["contrast_kcal_mol"]
                    - original["fixed_contrasts"][label]["contrast_kcal_mol"]
                    for label in ["early", "mid"]
                },
            )
        output = dict(
            selection=selection,
            connected=bool(fit["connected"]),
            overlap=fit["overlap"],
            f_k=fit["f_k"],
            estimates=estimate,
            changes_from_frozen=changes,
            interpretation="Initialization/transient sensitivity diagnostic only; no case is selected as best or promoted. Early one-way qdel changes do not justify equilibrium autocorrelation times.",
        )
        write(case_dir / "result.json", output)
        np.savez_compressed(
            case_dir / "weights_and_selection.npz",
            logweights=lw,
            original_frame_indices=indices,
            original_state_rows=active,
            counts=selected_counts,
        )
        results[case] = {
            "connected": output["connected"],
            "frames": len(indices),
            "states": len(active),
            "changes_from_frozen": changes,
        }
        LOG.info("Completed%s; connected=%s", case, fit["connected"])
    if any(
        hashlib.sha256(Path(name).read_bytes()).hexdigest() != sha
        for name, sha in manifest.items()
    ):
        raise ValueError("Post-fit source/input hash mismatch")
    write(
        HERE / "summary.json",
        dict(
            baseline_reproduction_errors=errors,
            cases=results,
            primary_replacement=False,
            sampling_converged=False,
            scope="Exactly three predeclared full-MBAR sensitivity fits; positive-count states only; unchanged native Hamiltonian and fixed reporting maps; no MD/bootstrap/coordinate tuning",
        ),
    )


if __name__ == "__main__":
    logging.basicConfig(level=logging.INFO, format="%(levelname)s %(message)s")
    main()
