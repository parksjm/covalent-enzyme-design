"""Recover exact192 conditional intervals with persisted, parity-gated refits."""

from __future__ import annotations

from concurrent.futures import ProcessPoolExecutor, as_completed
import hashlib
import json
from multiprocessing import get_context
import os
from pathlib import Path
import sys
from typing import Any

import numpy as np
import pymbar
import scipy

ROOT = Path(__file__).resolve().parents[1]
BASE = ROOT.parent / "release03"
sys.path.insert(0, str(BASE))
from runtime import verify  # noqa: E402
from ci_tools import aggregate, now, sha, tasks, write  # noqa: E402
import validated_fit as kernel  # noqa: E402
from nyl12_covalent import relay_pooled_estimator as estimator  # noqa: E402
from nyl12_covalent.relay_umbrella_cv import (  # noqa: E402
    RelayBiasWindow,
    cross_bias_energies,
)

OUTPUT = ROOT / "results"
WORK: tuple[Any, ...] | None = None


def event(phase: str, **details: Any) -> None:
    """Append native progress and atomically render current state."""
    record = dict(observed_utc=now(), phase=phase, **details)
    with (OUTPUT / "progress.jsonl").open("a") as stream:
        stream.write(json.dumps(record, allow_nan=False) + "\n")
    temporary = OUTPUT / "state.next.json"
    write(temporary, record)
    temporary.replace(OUTPUT / "state.json")


def initialize(
    reduced: np.ndarray, counts: np.ndarray, definitions: dict, initial: np.ndarray
) -> None:
    """Load one immutable pool and isolate each worker's solver traces."""
    global WORK
    WORK = reduced, counts, definitions, initial
    kernel.OUTPUT = OUTPUT / "workers" / str(os.getpid())
    kernel.OUTPUT.mkdir(parents=True, exist_ok=False)


def draw(index: int) -> tuple[int, str]:
    """Persist one exact seeded draw atomically without replacing failed draws."""
    if WORK is None:
        raise RuntimeError("Uninitialized sidecar worker")
    reduced, counts, definitions, initial = WORK
    chunk, seed = tasks()[index]
    ids = estimator.resampled_indices(counts, chunk, seed)
    lw, _, connected = kernel.fit(
        reduced[:, ids], counts, initial, f"draw{index:03d}", 1800
    )
    target = OUTPUT / "replicates" / f"replicate_{index:03d}.npz"
    temporary = target.with_suffix(".next.npz")
    np.savez_compressed(
        temporary,
        **kernel.profiles(lw, definitions, ids),
        connected=connected,
        seed=seed,
        chunk=chunk,
    )
    temporary.replace(target)
    return index, sha(target)


def main() -> None:
    """Qualify identical objective and indices before the bounded200-refit batch."""
    OUTPUT.mkdir(exist_ok=False)
    (OUTPUT / "replicates").mkdir()
    config = verify()
    actual = dict(
        numpy=np.__version__, scipy=scipy.__version__, pymbar=pymbar.__version__
    )
    if actual != config["numerical_versions"]:
        raise ValueError("Qualified numerical versions differ")
    for name, expected in json.loads(
        (BASE / "ci_data_sources.json").read_text()
    ).items():
        if sha(BASE / "ci_data" / name) != expected:
            raise ValueError("Pinned192 CI input differs: " + name)
    sources = json.loads((BASE / "ci_data/canonical_sources.json").read_text())
    reference = json.loads((BASE / "ci_data/point.json").read_text())
    with np.load(BASE / "ci_data/pool.npz") as pool:
        q, counts, saved = pool["q"], pool["counts"], pool["logweights"]
    if len(counts) != 192 or len(q) != 158400:
        raise ValueError("Wrong192 source pool")
    definitions = estimator.make_projections(q, sources["config"])
    reduced = (
        cross_bias_energies(
            dict(zip(("q_acyl", "q_act", "q_del"), q.T, strict=True)),
            [RelayBiasWindow(**state["bias"]) for state in sources["states"]],
        )
        / estimator.KT
    )
    digest = hashlib.sha256()
    for chunk, seed in tasks():
        digest.update(estimator.resampled_indices(counts, chunk, seed).tobytes())
    index_digest = digest.hexdigest()
    original = json.loads((BASE / "ci_results/canary_acceptance.json").read_text())
    if index_digest != original["fixed200_draw_indices_sha256"]:
        raise ValueError("Exact200 resampling indices differ")
    initial = np.asarray(reference["f_k"])
    event("point_parity_started", workers=3, exact200_indices_sha256=index_digest)
    lw, _, _ = kernel.fit(reduced, counts, initial, "point_warm", 600)
    delta = float(np.max(np.abs(lw - saved)))
    if delta > 1e-7:
        raise ValueError("192 fullpoint logweight parity failed")
    kernel.compare(
        kernel.profiles(lw, definitions, np.arange(len(q))),
        {k: v["pmf"] for k, v in reference["projections"].items()},
        "192fullpoint",
    )
    canaries = []
    for index in (0, 1):
        chunk, seed = tasks()[index]
        ids = estimator.resampled_indices(counts, chunk, seed)
        sub = reduced[:, ids]
        warm, _, _ = kernel.fit(sub, counts, initial, f"canary{index}_warm", 600)
        cold, _, _ = kernel.fit(sub, counts, None, f"canary{index}_cold", 600)
        difference = float(np.max(np.abs(warm - cold)))
        if difference > 1e-7:
            raise ValueError(f"Cold/warm logweight parity failed: {index}")
        kernel.compare(
            kernel.profiles(warm, definitions, ids),
            kernel.profiles(cold, definitions, ids),
            f"canary{index}",
        )
        canaries.append(dict(index=index, max_logweight_difference=difference))
    write(
        OUTPUT / "canary_acceptance.json",
        dict(
            accepted=True,
            point_max_logweight_difference=delta,
            canaries=canaries,
            exact200_indices_sha256=index_digest,
            numerical_versions=actual,
            tolerance=1e-7,
            unchanged_objective=True,
            unchanged_block_draws=True,
        ),
    )
    event("parity_accepted_running200", workers=3, completed_refits=0)
    inventory = {}
    with ProcessPoolExecutor(
        max_workers=3,
        mp_context=get_context("spawn"),
        initializer=initialize,
        initargs=(reduced, counts, definitions, initial),
    ) as pool:
        submitted = {pool.submit(draw, index): index for index in range(200)}
        for future in as_completed(submitted):
            index, digest = future.result()
            inventory[str(index)] = digest
            event(
                "refits_running",
                completed_refits=len(inventory),
                total_refits=200,
                last_index=index,
                last_sha256=digest,
            )
    draws = []
    for index, (chunk, seed) in enumerate(tasks()):
        path = OUTPUT / "replicates" / f"replicate_{index:03d}.npz"
        if sha(path) != inventory[str(index)]:
            raise ValueError("Persisted replicate changed")
        with np.load(path) as item:
            if int(item["seed"]) != seed or int(item["chunk"]) != chunk:
                raise ValueError("Seed/chunk differs")
            draws.append(
                ({name: item[name] for name in definitions}, bool(item["connected"]))
            )
    write(OUTPUT / "conditional_ci.json", aggregate(draws, list(definitions)))
    write(
        OUTPUT / "acceptance.json",
        dict(
            process_complete=True,
            conditional_200refit_CI=True,
            states=192,
            frames=158400,
            replicates=200,
            workers=3,
            fixed_seed=20261127,
            chunk_frames=100,
            block_ps=5,
            exact200_indices_sha256=index_digest,
            replicate_sha256=inventory,
            original_worker_untouched=True,
            sampling_converged=False,
            scientific_acceptance=False,
        ),
    )
    event("completed200", completed_refits=200, scientific_acceptance=False)


if __name__ == "__main__":
    try:
        main()
    except Exception as error:
        OUTPUT.mkdir(exist_ok=True)
        write(
            OUTPUT / "failure.json",
            dict(
                error_type=type(error).__name__,
                error=str(error),
                scientific_acceptance=False,
            ),
        )
        raise
