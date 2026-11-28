"""Full global MBAR refit for a fixed discard diagnostic variant."""

from __future__ import annotations
import json
import logging
import sys
import numpy as np
from nyl12_covalent.relay_pooled_estimator import (
    KT,
    make_projections,
    fit_logweights,
    evaluate,
    nullable,
)
from nyl12_covalent.relay_umbrella_cv import RelayBiasWindow, cross_bias_energies
from prepare_inputs import WORK, SOURCE, save


def main() -> None:
    """Fit all native cross-biases; warm initialization only for matched100 states."""
    name = sys.argv[1]
    folder = WORK / name
    sources = json.loads((folder / "sources.json").read_text())
    cached = np.load(folder / "input.npz")
    counts = cached["counts"]
    q = cached["q"]
    projected = make_projections(q, sources["config"])
    reduced = (
        cross_bias_energies(
            dict(zip(("q_acyl", "q_act", "q_del"), q.T, strict=True)),
            [RelayBiasWindow(**s["bias"]) for s in sources["states"]],
        )
        / KT
    )
    initial = None
    if name == "B":
        original = json.loads((SOURCE / "sources.json").read_text())
        if [s["state_id"] for s in sources["states"]] != [
            s["state_id"] for s in original["states"]
        ]:
            raise ValueError("Warm initializer state ordering differs")
        initial = np.asarray(json.loads((SOURCE / "point.json").read_text())["f_k"])
    weights, fit = fit_logweights(reduced, counts, initial_f_k=initial)
    result = evaluate(weights, projected, np.arange(len(q)))
    for projection in result.values():
        projection["pmf"] = nullable(projection["pmf"])
    save(
        folder / "point.json",
        dict(
            projections=result,
            connected=fit["connected"],
            f_k=fit["f_k"].tolist(),
            states=len(counts),
            frames=len(q),
            counts=counts.tolist(),
            diagnostic_only=True,
            uncertainty="Notcomputed",
            sampling_converged=False,
        ),
    )
    np.savez_compressed(folder / "weights.npz", logweights=weights, q=q, counts=counts)
    save(
        folder / "acceptance.json",
        dict(
            process_complete=True,
            full_global_native_crossbias_refit=True,
            connected=fit["connected"],
            warm_initializer_used=name == "B",
            source_main_horizon_ps=80,
            sampling_converged=False,
        ),
    )
    logging.info("Completed%s: %dframes", name, len(q))


if __name__ == "__main__":
    logging.basicConfig(level=logging.INFO)
    main()
