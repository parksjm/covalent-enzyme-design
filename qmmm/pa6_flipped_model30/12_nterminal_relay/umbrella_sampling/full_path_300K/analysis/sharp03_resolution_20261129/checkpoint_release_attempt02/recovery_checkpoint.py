"""Source-bound pooled point checkpoints with separate scientific gate records."""

from pathlib import Path

import numpy as np

from collection import collect
from joint_return_transport import read
from nyl12_covalent.relay_pooled_analysis import write
from nyl12_covalent.relay_pooled_estimator import paired_bootstrap, point
from nyl12_covalent.relay_umbrella_analysis_io import digest
from recovery_physical import native_pairs, physical_surface, plot_physical
from recovery_plot import plot_report, plot_full_path
from recovery_pairs_plot import plot_pairs


def assemble(bound: list[tuple[str, tuple]], horizons: dict, frozen: Path) -> dict:
    """Retain exact mixed horizons, canonical IDs, native parity and once-only discard.

    Args:
        bound: Explicit ordered canonical-ID/source bindings, without silent drops.
        horizons: Exact 10/15 ps accepted production prefix for every selected ID.
        frozen: Original unchanged accepted historical baseline.

    Returns:
        Complete pooled estimator input and native source proofs.
    """
    sources = read(frozen / "sources.json")
    with np.load(frozen / "weights.npz") as old:
        q, counts = [old["q"].copy()], list(map(int, old["counts"]))
    states = sources["states"].copy()
    if (
        len(counts) != len(states)
        or sum(counts) != len(q[0])
        or any(s["retained_frames"] != n for s, n in zip(states, counts, strict=True))
    ):
        raise ValueError("Frozen baseline count closure failed")
    if set(horizons) != {logical for logical, _ in bound} or not bound:
        raise ValueError("Explicit horizon inventory differs from selected states")
    proofs, seen = [], set()
    for logical, worker in bound:
        new = collect([worker], sources["config"], horizons[logical])
        state = new["states"][0]
        state["physical_state_id"] = state["state_id"]
        state["state_id"] = logical
        state["physical_source_base"] = str(worker[2])
        for proof in new["proofs"]:
            identity = tuple(sorted(proof["source_sha256"].items()))
            if identity in seen:
                raise ValueError("Duplicate native source across logical histories")
            seen.add(identity)
            proof["state_id"] = logical
            proofs.append(proof)
        states.append(state)
        q.append(new["q"])
        counts.extend(map(int, new["counts"]))
    counts_array, coordinates = np.array(counts), np.concatenate(q)
    if (
        len(set(s["state_id"] for s in states)) != len(states)
        or np.any(counts_array <= 0)
        or counts_array.sum() != len(coordinates)
    ):
        raise ValueError("Pooled unique state/frame count closure failed")
    return dict(
        q=coordinates,
        counts=counts_array,
        states=states,
        config=sources["config"],
        bootstrap_eligible=False,
        proofs=proofs,
    )


def history_dominance(data: dict, definitions: dict, lw: np.ndarray) -> dict:
    """Measure maximum per-history probability share in every projected cell.

    Args:
        data: Validated pooled observations and separate history counts.
        definitions: Exact fixed projection values, masks and bins.
        lw: Normalized global unbiased MBAR log weights.

    Returns:
        Maximum conditional history mass fraction per cell; None if unsupported.
    """
    history = np.repeat(np.arange(len(data["counts"])), data["counts"])
    result = {}
    for name, p in definitions.items():
        bins = np.searchsorted(p["edges"], p["values"], side="right") - 1
        size = len(p["edges"]) - 1
        use = p["mask"]
        bins[p["values"] == p["edges"][-1]] = size - 1
        if (
            not np.isfinite(p["values"][use]).all()
            or np.any(bins[use] < 0)
            or np.any(bins[use] >= size)
        ):
            raise ValueError("Selected history-dominance samples outside declared bins")
        maxima = np.full(size, -np.inf)
        np.maximum.at(maxima, bins[use], lw[use])
        weights = np.exp(lw[use] - maxima[bins[use]])
        combined = history[use] * size + bins[use]
        mass = np.bincount(
            combined, weights=weights, minlength=len(data["counts"]) * size
        ).reshape(-1, size)
        total = mass.sum(axis=0)
        fraction = np.divide(
            mass.max(axis=0), total, out=np.zeros(size), where=total > 0
        )
        result[name] = np.where(total > 0, fraction, None).tolist()
    return result


def write_checkpoint(
    data: dict,
    bound: list[tuple[str, tuple]],
    horizons: dict,
    frozen: Path,
    output: Path,
    conditional_ci: bool = False,
) -> None:
    """Fit one explicit dataset; scientific convergence remains a separate gate.

    Args:
        data: Fully source-validated q/counts/states/config/proofs estimator input.
        bound: Exact logical histories and physical source tuples.
        horizons: Exact per-history 10/15 ps production prefixes.
        frozen: Original accepted baseline, bound by caller's verified pins.
        output: Fresh attempt directory.
        conditional_ci: Explicitly request established 200-refit 5 ps block CI.
    """
    if (
        len(data["counts"]) != len(data["states"])
        or sum(data["counts"]) != len(data["q"])
        or len({s["state_id"] for s in data["states"]}) != len(data["states"])
    ):
        raise ValueError("Writer requires unique complete state/frame closure")
    eligible = bool(np.all(data["counts"] >= 200) and np.all(data["counts"] % 100 == 0))
    if conditional_ci and not eligible:
        raise ValueError("Require two retained5ps blocks in every history for CI")
    data["bootstrap_eligible"] = eligible
    output.mkdir(parents=True, exist_ok=False)
    write(
        output / "request.json",
        dict(
            frozen_sha256={
                n: digest(frozen / n) for n in ("sources.json", "weights.npz")
            },
            new_horizons_ps=horizons,
            all_states=data["states"],
            proofs=data["proofs"],
            discard_once_ps=5,
            common_new_prefix=len(set(horizons.values())) == 1,
            scope="Explicit activation diagnostic"
            if not conditional_ci
            else "Explicit full checkpoint",
            primary_replacement=False,
        ),
    )
    report, definitions, reduced, lw = point(data)
    distinct = sorted(set(horizons.values()))
    report["supplemental_horizon_ps"] = distinct[0] if len(distinct) == 1 else distinct
    report["all_states"] = data["states"]
    report["CI_status"] = "Point only" if not conditional_ci else "Conditional200refit"
    report["projection_roles"] = dict(
        primary="physical_joint.json: F(q_acyl,q_act), with q_del strata",
        BGP="diagnostic; activation reporter/path interpretation unresolved",
        physical_endpoint_basins="unresolved",
    )
    write(output / "point.json", report)
    np.savez_compressed(
        output / "weights.npz",
        q=data["q"],
        counts=data["counts"],
        logweights=lw,
        f_k=np.array(report["f_k"]),
    )
    physical = physical_surface(data["q"], lw)
    write(output / "physical_joint.json", physical)
    native = native_pairs(bound, horizons, data["config"])
    write(output / "opposite_start_native.json", native)
    write(
        output / "cross_bias_acceptance.json",
        dict(
            states=len(data["counts"]),
            frames=len(data["q"]),
            matrix_shape=list(reduced.shape),
            finite=bool(np.isfinite(reduced).all()),
            connected=report["connected"],
            silent_drops=0,
            exact_native_bias=True,
        ),
    )
    write(
        output / "scientific_gates.json",
        dict(
            maximum_history_weight_fraction=history_dominance(data, definitions, lw),
            local_ESS_source="point.json/projections/*/ESS",
            maximum_frame_weight_source="point.json/projections/*/maximum_frame_weight_fraction",
            opposite_start_agreement="unresolved; inspect native paired populations",
            time_block_stability="unresolved; separate matched temporal fits required",
            two_retained_5ps_blocks_every_history=eligible,
            sampling_converged=False,
            scientific_acceptance=False,
        ),
    )
    if not np.isfinite(reduced).all() or not report["connected"]:
        raise ValueError("Nonfinite/disconnected global matrix; stop acceptance")
    plot_physical(physical, output / "physical_joint.png")
    plot_pairs(native, output)
    plot_report(report, definitions, output)
    plot_full_path(report, definitions, output)
    if conditional_ci:
        intervals = paired_bootstrap(
            reduced, data["counts"], definitions, chunk=100, replicates=200, workers=4
        )
        write(output / "conditional_ci.json", intervals)
        plot_report(report, definitions, output, intervals)
    write(
        output / "acceptance.json",
        dict(
            process_complete=True,
            sampling_converged=False,
            scientific_acceptance=False,
            primary_replacement=False,
            conditional_200refit_CI=conditional_ci,
            new_histories=len(bound),
            new_horizons_ps=horizons,
        ),
    )


def checkpoint(
    bound: list[tuple[str, tuple]],
    horizons: dict,
    frozen: Path,
    output: Path,
    conditional_ci: bool = False,
) -> None:
    """Collect the fixed historical baseline plus explicit new accepted prefixes.

    Args:
        bound: Canonical-ID and native-source bindings.
        horizons: Explicit accepted new-history production prefixes.
        frozen: Immutable source-bound baseline directory.
        output: Fresh checkpoint output directory.
        conditional_ci: Request established uncertainty only when eligible.
    """
    data = assemble(bound, horizons, frozen)
    write_checkpoint(data, bound, horizons, frozen, output, conditional_ci)
