"""Gate an execution-only parallel CI scheduler on native full-point parity."""

import argparse
from concurrent.futures import ProcessPoolExecutor, as_completed
import hashlib
import json
import logging
from multiprocessing import get_context
from pathlib import Path
import sys
import time

import numpy as np
import pymbar
import scipy

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "src"))

from nyl12_covalent import relay_pooled_sources  # noqa: E402

# Relocate only the imported helper's filesystem location; its bytes are pinned.
relay_pooled_sources.FIXED = ROOT / "fixed"

from nyl12_covalent.relay_pooled_estimator import (  # noqa: E402
    draw,
    initialize,
    point,
    resampled_indices,
)

from ci_tools import aggregate, now, sha, tasks  # noqa: E402
from ci_tools import write  # noqa: E402


def verify_bundle() -> dict:
    """Verify every transferred source/cache and exact numerical package versions."""
    manifest = json.loads((ROOT / "bundle_manifest.json").read_text())
    for name, expected in manifest["files"].items():
        if sha(ROOT / name) != expected:
            raise ValueError(f"Transferred file hash differs: {name}")
    expected = manifest["runtime"]
    actual = dict(
        numpy=np.__version__, scipy=scipy.__version__, pymbar=pymbar.__version__
    )
    if actual != expected["numerical_versions"]:
        raise ValueError(f"Numerical dependency version mismatch: {actual}")
    if sha(Path(expected["remote_project_lock"])) != expected["uv_lock_sha256"]:
        raise ValueError("Remote project uv.lock differs")
    return dict(
        python=sys.version,
        executable=sys.executable,
        numerical_versions=actual,
        bundle_manifest_sha256=sha(ROOT / "bundle_manifest.json"),
    )


def canary(output: Path, runtime: dict) -> tuple:
    """Refit exact data and require cross-bias, projection and full-point parity."""
    reference = json.loads((ROOT / "data/point.json").read_text())
    sources = json.loads((ROOT / "data/canonical_sources.json").read_text())
    parity = json.loads((ROOT / "data/parity_reference.json").read_text())
    with np.load(ROOT / "data/pool.npz") as pool:
        data = dict(
            q=pool["q"].copy(),
            counts=pool["counts"].copy(),
            config=sources["config"],
            states=sources["states"],
            bootstrap_eligible=True,
        )
        cached_bgp = pool["s_BGP"].copy()
    report, definitions, reduced, logweights = point(data)
    if not report["connected"] or not np.isfinite(reduced).all():
        raise ValueError("Remote full point is disconnected/nonfinite")
    if hashlib.sha256(reduced.tobytes()).hexdigest() != parity["reduced_sha256"]:
        raise ValueError("Exact full native cross-bias matrix parity failed")
    if not np.allclose(definitions["BGP"]["values"], cached_bgp, atol=5e-14, rtol=0):
        raise ValueError("Actual smooth BGP projection parity failed")
    with np.load(ROOT / "data/weights.npz") as weights:
        if not np.array_equal(weights["q"], data["q"]):
            raise ValueError("Reference coordinates differ")
        difference = float(np.max(np.abs(weights["logweights"] - logweights)))
        if difference > 1e-7:
            raise ValueError(f"Global logweight parity failed: {difference}")
    maximum_pmf_delta = 0.0
    for name, profile in report["projections"].items():
        actual = np.array(profile["pmf"], float)
        expected = np.array(reference["projections"][name]["pmf"], float)
        if not np.array_equal(np.isfinite(actual), np.isfinite(expected)):
            raise ValueError(f"Projection support differs: {name}")
        use = np.isfinite(expected)
        delta = float(np.max(np.abs(actual[use] - expected[use])))
        maximum_pmf_delta = max(maximum_pmf_delta, delta)
        if delta > 1e-7:
            raise ValueError(f"Point PMF parity failed: {name}; {delta}")
    # Index sequence covers every fixed seed and uses the frozen resampler itself.
    index_hash = hashlib.sha256()
    for chunk, seed in tasks():
        index_hash.update(resampled_indices(data["counts"], chunk, seed).tobytes())
    if index_hash.hexdigest() != parity["resampling_indices_sha256"]:
        raise ValueError("The exact200 block-resampling draws differ")
    report["all_states"] = data["states"]
    report["supplemental_horizon_ps"] = 15
    report["CI_status"] = "Conditional200refit"
    write(output / "point.json", report)
    np.savez_compressed(
        output / "weights.npz",
        q=data["q"],
        counts=data["counts"],
        logweights=logweights,
        f_k=np.array(report["f_k"]),
    )
    write(
        output / "canary_acceptance.json",
        dict(
            qualified=True,
            observed_utc=now(),
            runtime=runtime,
            exact_cross_bias=True,
            exact_all200_resampling_indices=True,
            max_logweight_difference=difference,
            max_pmf_difference_kcal_mol=maximum_pmf_delta,
            tolerance=1e-7,
            scientific_acceptance=False,
        ),
    )
    return data, definitions, reduced


def main(output: Path, workers: int) -> None:
    """Run an exact-source canary then200 unchanged seeded draws concurrently."""
    if workers not in (8, 12):
        raise ValueError("Explicit Azalea resource authorization requires8or12workers")
    runtime = verify_bundle()
    output.mkdir(parents=True, exist_ok=False)
    write(
        output / "native_state.json",
        dict(
            observed_utc=now(),
            phase="full_point_parity_canary",
            completed_refits=0,
            workers=workers,
            runtime=runtime,
            scientific_acceptance=False,
        ),
    )
    data, definitions, reduced = canary(output, runtime)
    logging.info(
        "Canary passed; releasing exact200 paired5ps refits with%dworkers", workers
    )
    chunk_tasks = tasks()
    draws = [None] * len(chunk_tasks)
    replicas = output / "replicates"
    replicas.mkdir()
    started = time.monotonic()
    with ProcessPoolExecutor(
        max_workers=workers,
        mp_context=get_context("spawn"),
        initializer=initialize,
        initargs=(reduced, data["counts"], definitions),
    ) as pool:
        submitted = {pool.submit(draw, task): i for i, task in enumerate(chunk_tasks)}
        for completed, future in enumerate(
            as_completed(submitted, timeout=6 * 3600), 1
        ):
            index = submitted[future]
            result = future.result()
            draws[index] = result
            np.savez_compressed(
                replicas / f"replicate_{index:03d}.npz",
                **result[0],
                connected=result[1],
                seed=chunk_tasks[index][1],
                chunk=100,
            )
            elapsed = time.monotonic() - started
            write(
                output / "native_state.json",
                dict(
                    observed_utc=now(),
                    phase="conditional_200refit",
                    workers=workers,
                    completed_refits=completed,
                    total_refits=200,
                    elapsed_seconds=elapsed,
                    estimated_remaining_seconds=elapsed / completed * (200 - completed),
                    disconnected_refits=sum(not d[1] for d in draws if d is not None),
                    scientific_acceptance=False,
                ),
            )
    intervals = aggregate(draws, list(definitions))
    write(output / "conditional_ci.json", intervals)
    write(
        output / "acceptance.json",
        dict(
            process_complete=True,
            conditional_200refit_CI=True,
            new_histories=52,
            states=174,
            frames=151200,
            workers=workers,
            fixed_seed=20261127,
            chunk_frames=100,
            block_ps=5,
            replicates=200,
            exact_source_canary_sha256=sha(output / "canary_acceptance.json"),
            sampling_converged=False,
            scientific_acceptance=False,
        ),
    )
    write(
        output / "native_state.json",
        dict(
            observed_utc=now(),
            phase="complete",
            completed_refits=200,
            total_refits=200,
            workers=workers,
            scientific_acceptance=False,
            sampling_converged=False,
        ),
    )


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("output", type=Path)
    parser.add_argument("--workers", required=True, type=int)
    args = parser.parse_args()
    logging.basicConfig(level=logging.INFO)
    try:
        main(args.output, args.workers)
    except Exception as error:
        args.output.mkdir(parents=True, exist_ok=True)
        write(
            args.output / "failure.json",
            dict(error_type=type(error).__name__, error=str(error), observed_utc=now()),
        )
        raise
