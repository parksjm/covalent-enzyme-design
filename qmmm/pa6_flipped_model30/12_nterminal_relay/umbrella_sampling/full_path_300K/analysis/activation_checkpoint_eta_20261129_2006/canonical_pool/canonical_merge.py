"""Exact-prefix canonical replacement over an immutable accepted pool."""

from copy import deepcopy
from pathlib import Path

import numpy as np

from collection import collect
from joint_return_transport import read


def validate(data: dict) -> None:
    """Reject ambiguous identities, nonfinite coordinates and broken frame closure."""
    states, counts, q = data["states"], np.asarray(data["counts"]), data["q"]
    ids = [s["state_id"] for s in states]
    if len(ids) != len(set(ids)):
        raise ValueError("Duplicate logical state")
    if (
        len(states) != len(counts)
        or q.shape != (int(sum(counts)), 3)
        or np.any(counts <= 0)
        or not np.isfinite(q).all()
        or any(s["retained_frames"] != n for s, n in zip(states, counts, strict=True))
    ):
        raise ValueError("State/frame closure failed")


def merge(baseline: dict, updates: list[dict], replacement_ids: set[str]) -> dict:
    """Replace declared histories only after exact old-coordinate and metadata proofs.

    Args:
        baseline: Accepted immutable pool with observations in state order.
        updates: One collected, normalized state per record with q and proofs.
        replacement_ids: Complete explicitly declared replacement inventory.

    Returns:
        Complete ordered canonical pool and auditable replacement records.
    """
    validate(baseline)
    old = {s["state_id"]: i for i, s in enumerate(baseline["states"])}
    ids = [u["states"][0]["state_id"] for u in updates]
    if len(ids) != len(set(ids)):
        raise ValueError("Duplicate update logical state")
    if set(ids) & set(old) != replacement_ids:
        raise ValueError("Replacement inventory differs")
    pieces = list(np.split(baseline["q"], np.cumsum(baseline["counts"])[:-1]))
    states = deepcopy(baseline["states"])
    proofs = [
        deepcopy(p) for p in baseline["proofs"] if p["state_id"] not in replacement_ids
    ]
    seen = {tuple(sorted(p["source_sha256"].items())) for p in proofs}
    records = []
    for update in updates:
        validate(update)
        if len(update["states"]) != 1:
            raise ValueError("Exactly one state per update required")
        state = update["states"][0]
        logical = state["state_id"]
        horizon = state["production_horizon_ps"]
        if (
            horizon not in (10, 15)
            or state["discard_once_ps"] != 5
            or len(update["q"]) != (horizon - 5) * 20
        ):
            raise ValueError("Unauthorized horizon or discard")
        for proof in update["proofs"]:
            if proof["state_id"] != logical:
                raise ValueError("Proof identity differs")
            identity = tuple(sorted(proof["source_sha256"].items()))
            if identity in seen:
                raise ValueError("Duplicate physical source")
            seen.add(identity)
        proofs.extend(deepcopy(update["proofs"]))
        if logical in old:
            index = old[logical]
            previous = states[index]
            for key in ("bias", "source_lineage", "discard_once_ps"):
                if previous[key] != state[key]:
                    raise ValueError(f"Replacement {key} differs: {logical}")
            before = pieces[index]
            after = update["q"]
            if len(after) < len(before) or not np.array_equal(
                before, after[: len(before)]
            ):
                delta = (
                    float(np.max(np.abs(before - after[: len(before)])))
                    if len(after) >= len(before)
                    else None
                )
                raise ValueError(f"Exact prefix mismatch: {logical}; max_abs={delta}")
            old_proofs = [p for p in baseline["proofs"] if p["state_id"] == logical]
            new_hashes = {
                tuple(sorted(p["source_sha256"].items())) for p in update["proofs"]
            }
            if any(
                tuple(sorted(p["source_sha256"].items())) not in new_hashes
                for p in old_proofs
            ):
                raise ValueError("Original native source proof missing")
            records.append(
                dict(
                    state_id=logical,
                    old_frames=len(before),
                    new_frames=len(after),
                    exact_prefix_equal=True,
                    metadata_equal=True,
                    old_native_hashes_preserved=True,
                )
            )
            states[index], pieces[index] = deepcopy(state), after.copy()
        else:
            states.append(deepcopy(state))
            pieces.append(update["q"].copy())
    result = dict(
        q=np.concatenate(pieces),
        counts=np.array([len(q) for q in pieces]),
        states=states,
        proofs=proofs,
        config=deepcopy(baseline["config"]),
        replacements=records,
        bootstrap_eligible=False,
    )
    validate(result)
    return result


def assemble(
    bound: list[tuple[str, tuple]],
    horizons: dict,
    frozen: Path,
    replacement_ids: set[str],
) -> dict:
    """Collect qualified native prefixes and merge without duplicate observations."""
    sources = read(frozen / "sources.json")
    with np.load(frozen / "weights.npz") as weights:
        baseline = dict(sources, q=weights["q"].copy(), counts=weights["counts"].copy())
    if set(horizons) != {logical for logical, _ in bound}:
        raise ValueError("Explicit horizons differ from bindings")
    updates = []
    for logical, worker in bound:
        cfg, _, base = worker
        for key in ("physical_hamiltonian_sha256", "temperature_K"):
            if cfg[key] != baseline["config"][key]:
                raise ValueError(f"Native scientific configuration differs: {key}")
        update = collect([worker], baseline["config"], horizons[logical])
        state = update["states"][0]
        state["physical_state_id"] = state["state_id"]
        state["physical_source_base"] = str(base)
        state["state_id"] = logical
        for proof in update["proofs"]:
            proof["state_id"] = logical
        updates.append(update)
    return merge(baseline, updates, replacement_ids)
