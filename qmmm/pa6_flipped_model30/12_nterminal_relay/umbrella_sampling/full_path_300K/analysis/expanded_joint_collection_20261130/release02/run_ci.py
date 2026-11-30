"""Exact original200 fixed5ps-block robust-solver refits for the final192 pool."""

from __future__ import annotations

import hashlib
import json
import numpy as np
import pymbar
import scipy

from collection_contract import validate_final
from combination_gate import combination_gate
from ci_contract import point_parity
from recovery_plot import plot_report
from runtime import BASE, journal, verify
from nyl12_covalent.neb_umbrella_campaign import digest, write_json
from nyl12_covalent.relay_pooled_estimator import (
    paired_bootstrap,
    point,
    resampled_indices,
)


def main() -> None:
    """Require exact source-pool and point/logweight parity before original200 draws."""
    config = verify()
    versions = dict(
        numpy=np.__version__, scipy=scipy.__version__, pymbar=pymbar.__version__
    )
    if versions != config["numerical_versions"]:
        raise ValueError("Qualified numerical dependency versions differ")
    for name, sha in json.loads((BASE / "ci_data_sources.json").read_text()).items():
        if digest(BASE / "ci_data" / name) != sha:
            raise ValueError("CI frozen final pool changed")
    source = BASE / "ci_data"
    sources = json.loads((source / "canonical_sources.json").read_text())
    with np.load(source / "pool.npz") as pool:
        q, counts, saved = (
            pool["q"].copy(),
            pool["counts"].copy(),
            pool["logweights"].copy(),
        )
    data = dict(
        q=q,
        counts=counts,
        states=sources["states"],
        config=sources["config"],
        bootstrap_eligible=True,
    )
    validate_final(data, config["expected_counts"])
    gate = combination_gate(config)
    if (
        not gate["accepted"]
        or gate["descriptor_sha256"] != sources["combination_gate"]["descriptor_sha256"]
    ):
        raise ValueError(
            "Final192 CI requires same accepted cross-build energy/forces proof as its point pool"
        )
    write_json(BASE / "ci_phase.json", dict(phase="exact192_point_logweight_parity"))
    journal(
        "intent", "Recompute full192 exact frozenrobustMBAR point; require1e-7 parity"
    )
    report, definitions, reduced, weights = point(data)
    parity = point_parity(
        json.loads((source / "point.json").read_text()), report, saved, weights
    )
    seeds = np.random.SeedSequence(20261127).generate_state(200)
    index_hash = hashlib.sha256()
    for seed in seeds:
        index_hash.update(resampled_indices(counts, 100, int(seed)).tobytes())
    output = BASE / "ci_results"
    output.mkdir()
    parity.update(
        states=192,
        frames=158400,
        fixed200_draw_indices_sha256=index_hash.hexdigest(),
        no_warmstart=True,
    )
    write_json(output / "canary_acceptance.json", parity)
    journal("outcome", "Final192 point/logweight parity passed:" + json.dumps(parity))
    write_json(
        BASE / "ci_phase.json",
        dict(phase="original200_fixed5ps_refits", workers=4, replicates=200),
    )
    journal(
        "intent",
        "Call exactpaired_bootstrap(reduced,counts,definitions,chunk=100,replicates=200,workers=4); originalrobustsolver; no warmstart",
    )
    intervals = paired_bootstrap(
        reduced, counts, definitions, chunk=100, replicates=200, workers=4
    )
    if any(len(value["replicates_pmf"]) != 200 for value in intervals.values()):
        raise ValueError("Require all200 paired refits")
    write_json(output / "conditional_ci.json", intervals)
    report.update(
        all_states=sources["states"],
        supplemental_horizon_ps="expanded192 matchedsource",
        CI_status="Conditional200refit",
    )
    write_json(output / "point.json", report)
    np.savez_compressed(output / "weights.npz", q=q, counts=counts, logweights=weights)
    plot_report(report, definitions, output, intervals=intervals)
    write_json(
        output / "acceptance.json",
        dict(
            process_complete=True,
            states=192,
            frames=158400,
            conditional_200refit_CI=True,
            replicates=200,
            block_ps=5,
            chunk_frames=100,
            fixed_seed=20261127,
            workers=4,
            direct_original_paired_bootstrap=True,
            no_warmstart=True,
            disconnected_refits=max(
                v["disconnected_replicates"] for v in intervals.values()
            ),
            sampling_converged=False,
            scientific_acceptance=False,
        ),
    )
    journal(
        "outcome",
        "Exact192 matching200 conditional refits/render completed; unsupported bins remainnull; convergence unresolved",
    )


if __name__ == "__main__":
    main()
