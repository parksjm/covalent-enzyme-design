"""History identity, once-only discard and exact expanded-pool acceptance."""

from __future__ import annotations

import numpy as np

from checkpoint_merge import merge_chunks


def assemble(
    q: np.ndarray, states: list[dict], counts: np.ndarray, jobs: list[dict]
) -> dict:
    """Append each accepted prefix once to the frozen baseline and add new states.

    Args:
        q: Frozen174-state retained coordinates.
        states: Source-bound baseline state records.
        counts: Separate retained baseline sample counts.
        jobs: Validated native caches and explicit stable logical identities.

    Returns:
        Canonical full pool, proofs and actual available production prefixes.
    """
    updates, proofs, prefixes = [], [], {}
    csv_sources: set[str] = set()
    for job in jobs:
        blocks = job["blocks"]
        prefixes[job["state_id"]] = len(blocks)
        if not blocks:
            continue
        values = np.concatenate([block[0] for block in blocks])
        times = np.concatenate([block[1] for block in blocks])
        if not np.allclose(np.diff(times), 0.05, rtol=0, atol=1e-4):
            raise ValueError("Accepted production prefix clock has a gap")
        if any(len(block[0]) != 100 for block in blocks):
            raise ValueError("Production chunks must be exact5ps/100frame blocks")
        for _, _, proof in blocks:
            native = proof["native"]
            if native["bias"] != job["bias"] or native["pmf_included"] is not True:
                raise ValueError("Production native bias/role differs")
            csv_hashes = [
                v for k, v in native["source_sha256"].items() if k.endswith(".csv")
            ]
            if len(csv_hashes) != 1 or csv_hashes[0] in csv_sources:
                raise ValueError("Duplicated or missing physical production CSV")
            csv_sources.add(csv_hashes[0])
        if job["new_history"]:
            if len(blocks) < 2:
                continue
            values = values[100:]
        updates.append(
            dict(
                state_id=job["state_id"],
                bias=job["bias"],
                new_history=job["new_history"],
                q=values,
                production_horizon_ps=5 * len(blocks)
                + (0 if job["new_history"] else 15),
                source_lineage=job["lineage"],
            )
        )
        proofs.extend(block[2] for block in blocks)
    result = merge_chunks(q, states, counts, updates)
    result.update(
        proofs=proofs,
        production_prefixes=prefixes,
        bootstrap_eligible=bool(np.all(result["counts"] >= 200)),
    )
    return result


def validate_final(data: dict, expected: dict[str, int]) -> None:
    """Require all192 independent histories and158400 retained samples for CI.

    Args:
        data: Assembled current native accepted pool.
        expected: Exact prospectively frozen logical identity/count contract.
    """
    ids = [state["state_id"] for state in data["states"]]
    counts = data["counts"]
    if len(ids) != 192 or len(set(ids)) != 192 or len(expected) != 192:
        raise ValueError("Expanded final requires exactly192 unique histories")
    if dict(zip(ids, map(int, counts), strict=True)) != expected:
        raise ValueError("Expanded final history/count contract differs")
    if data["q"].shape != (158400, 3) or counts.sum() != 158400:
        raise ValueError("Expanded final requires158400 retained frames")
    if counts.dtype.kind not in "iu" or np.any(counts < 200) or np.any(counts % 100):
        raise ValueError("Each lineage requires two retained5ps blocks before CI")
    if not np.isfinite(data["q"]).all():
        raise ValueError("Expanded final contains nonfinite coordinates")
