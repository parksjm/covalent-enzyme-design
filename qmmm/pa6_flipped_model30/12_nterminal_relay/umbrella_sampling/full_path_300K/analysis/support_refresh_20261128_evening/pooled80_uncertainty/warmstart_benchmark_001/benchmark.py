"""Benchmark exact cold versus point-offset warm initialization for one real draw."""

from __future__ import annotations
import json
import logging
from pathlib import Path
import time
import numpy as np
from pymbar import MBAR
from scipy.special import logsumexp
from nyl12_covalent import relay_pooled_estimator as estimator
from nyl12_covalent.neb_umbrella_analysis import components
from nyl12_covalent.relay_umbrella_cv import RelayBiasWindow, cross_bias_energies


def main() -> None:
    """Time identical fits and require gauge, full-weight, projection and graph parity."""
    work = Path(__file__).resolve().parent
    inputs = json.loads((work / "input.json").read_text())
    source = Path(inputs["source"])
    config = json.loads((source / "sources.json").read_text())
    cached = np.load(source / "weights.npz")
    q, counts = cached["q"], cached["counts"]
    point = json.loads(Path(inputs["point"]).read_text())
    seed = int(np.random.SeedSequence(20261127).generate_state(200)[0])
    ids = estimator.resampled_indices(counts, 100, seed)
    projections = estimator.make_projections(q, config["config"])
    reduced = (
        cross_bias_energies(
            dict(zip(("q_acyl", "q_act", "q_del"), q.T, strict=True)),
            [RelayBiasWindow(**s["bias"]) for s in config["states"]],
        )
        / estimator.KT
    )
    sampled = reduced[:, ids]
    outputs = {}
    for label, initial in (("cold", None), ("warm", np.array(point["f_k"]))):
        start = time.monotonic()
        fit = MBAR(
            sampled,
            counts,
            verbose=False,
            solver_protocol="robust",
            initial_f_k=initial,
        )
        fit_seconds = time.monotonic() - start
        lw = -logsumexp(np.log(counts)[:, None] + fit.f_k[:, None] - sampled, axis=0)
        lw -= logsumexp(lw)
        overlap = fit.compute_overlap()["matrix"]
        pmfs = estimator.evaluate(lw, projections, ids, support_stats=False)
        outputs[label] = dict(
            f_k=fit.f_k - fit.f_k[0],
            logweights=lw,
            overlap=overlap,
            pmfs=pmfs,
            fit_seconds=fit_seconds,
            total_seconds=time.monotonic() - start,
        )
        np.savez(
            work / f"{label}.npz",
            f_k=outputs[label]["f_k"],
            logweights=lw,
            overlap=overlap,
        )
        logging.info("%s fit %.3f seconds", label, fit_seconds)
        (work / f"{label}_timing.json").write_text(
            json.dumps({"fit_seconds": fit_seconds}) + "\n"
        )
    cold, warm = outputs["cold"], outputs["warm"]
    errors = {}
    for key in ("f_k", "logweights"):
        error = float(np.max(np.abs(cold[key] - warm[key])))
        np.testing.assert_allclose(cold[key], warm[key], atol=1e-8, rtol=0)
        errors[key] = error
    for name in projections:
        a, b = (x["pmfs"][name]["pmf"] for x in (cold, warm))
        assert np.array_equal(np.isfinite(a), np.isfinite(b))
        np.testing.assert_allclose(a, b, atol=1e-5, rtol=0, equal_nan=True)
        errors[name + "_kcal_mol"] = float(
            np.max(np.abs(a[np.isfinite(a)] - b[np.isfinite(b)]))
        )
    assert components(cold["overlap"]) == components(warm["overlap"])
    report = dict(
        accepted=True,
        seed=seed,
        chunk_frames=100,
        states=len(counts),
        frames=len(q),
        cold_seconds=cold["fit_seconds"],
        warm_seconds=warm["fit_seconds"],
        speedup=cold["fit_seconds"] / warm["fit_seconds"],
        max_errors=errors,
        source_continuity_graph_unchanged=True,
        numerical_initialization_only=True,
    )
    (work / "acceptance.json").write_text(json.dumps(report, indent=2) + "\n")
    logging.info("accepted: %s", json.dumps(report))


if __name__ == "__main__":
    logging.basicConfig(level=logging.INFO)
    main()
