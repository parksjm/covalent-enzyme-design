"""Unchanged validated warm-start fit kernel; numerical behavior qualified by parity."""

from __future__ import annotations
import copy
import json
import logging
from pathlib import Path
import signal
import time
import numpy as np
from scipy.special import logsumexp
from pymbar import MBAR, mbar_solvers
from nyl12_covalent import relay_pooled_estimator as estimator
from nyl12_covalent.neb_umbrella_analysis import components
from ci_tools import now, write

OUTPUT = Path(__file__).resolve().parents[1] / "results"


def event(phase: str, **details: object) -> None:
    """Append exact diagnostic progress without changing native job state."""
    record = dict(observed_utc=now(), phase=phase, **details)
    with (OUTPUT / "progress.jsonl").open("a") as stream:
        stream.write(json.dumps(record, allow_nan=False) + "\n")
    write(OUTPUT / "state.json", record)
    logging.info("%s %s", phase, details)


def expired(signum: int, frame: object) -> None:
    """Stop only this sidecar's own capped numerical calculation."""
    raise TimeoutError("Sidecar fit exceeded its explicit wall-clock cap")


def fit(
    reduced: np.ndarray,
    counts: np.ndarray,
    initial: np.ndarray | None,
    label: str,
    seconds: int,
) -> tuple[np.ndarray, np.ndarray, bool]:
    """Run unchanged robust MBAR objective with strict residual verification."""
    original = mbar_solvers.solve_mbar_once
    started = time.monotonic()

    def traced(*args: object, **kwargs: object) -> tuple:
        stage_started = time.monotonic()
        solved, result = original(*args, **kwargs)
        event(
            "solver_stage",
            label=label,
            method=kwargs.get("method"),
            iterations=int(result.get("nit", -1)),
            evaluations=int(result.get("nfev", -1)),
            success=bool(result.get("success", False)),
            seconds=time.monotonic() - stage_started,
            message=str(result.get("message", "")),
        )
        return solved, result

    event(
        "fit_started", label=label, cap_seconds=seconds, warm_start=initial is not None
    )
    signal.signal(signal.SIGALRM, expired)
    signal.alarm(seconds)
    mbar_solvers.solve_mbar_once = traced
    try:
        fitted = MBAR(
            reduced,
            counts,
            verbose=False,
            initial_f_k=None if initial is None else initial.copy(),
            solver_protocol=copy.deepcopy(mbar_solvers.ROBUST_SOLVER_PROTOCOL),
            maximum_iterations=1000,
            relative_tolerance=1e-7,
        )
        gradient = np.asarray(mbar_solvers.mbar_gradient(reduced, counts, fitted.f_k))
        updated = np.asarray(
            mbar_solvers.self_consistent_update(reduced, counts, fitted.f_k)
        )
        updated -= updated[0]
        residual = float(np.max(np.abs(updated - fitted.f_k)))
        raw_gradient = float(np.max(np.abs(gradient)))
        scaled_gradient = float(np.max(np.abs(gradient / counts)))
        connected = len(components(fitted.compute_overlap()["matrix"])) == 1
        event(
            "fit_finished",
            label=label,
            seconds=time.monotonic() - started,
            gradient_inf=raw_gradient,
            gradient_l2=float(np.linalg.norm(gradient)),
            gradient_per_count_inf=scaled_gradient,
            fixed_point_inf=residual,
            connected=connected,
        )
        np.savez_compressed(
            OUTPUT / f"{label}_fit.npz",
            f_k=fitted.f_k,
            gradient=gradient,
            fixed_point_residual=updated - fitted.f_k,
        )
        if (
            not connected
            or residual > 1e-8
            or raw_gradient > 1e-6
            or scaled_gradient > 1e-10
        ):
            raise ValueError("Strict MBAR connectedness/residual acceptance failed")
        lw = -logsumexp(np.log(counts)[:, None] + fitted.f_k[:, None] - reduced, axis=0)
        lw -= logsumexp(lw)
        return lw, fitted.f_k.copy(), connected
    finally:
        signal.alarm(0)
        mbar_solvers.solve_mbar_once = original


def compare(actual: dict, expected: dict, label: str) -> float:
    """Require identical support and PMF parity at 1e-7 kcal/mol."""
    maximum = 0.0
    for name, values in actual.items():
        reference = np.asarray(expected[name], float)
        values = np.asarray(values, float)
        if not np.array_equal(np.isfinite(values), np.isfinite(reference)):
            raise ValueError(f"Support parity failed: {label}/{name}")
        use = np.isfinite(reference)
        maximum = max(maximum, float(np.max(np.abs(values[use] - reference[use]))))
    if maximum > 1e-7:
        raise ValueError(f"PMF parity failed: {label}: {maximum}")
    event("pmf_parity", label=label, max_pmf_delta_kcal_mol=maximum, tolerance=1e-7)
    return maximum


def profiles(lw: np.ndarray, definitions: dict, indices: np.ndarray) -> dict:
    """Use original physical bins and paired projection implementation."""
    values = estimator.evaluate(lw, definitions, indices, support_stats=False)
    return {name: value["pmf"] for name, value in values.items()}
