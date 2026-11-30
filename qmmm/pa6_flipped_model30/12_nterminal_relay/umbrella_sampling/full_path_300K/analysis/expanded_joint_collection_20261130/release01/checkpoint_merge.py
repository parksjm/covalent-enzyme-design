"""Canonical history-preserving concatenation of accepted continuation chunks."""

from __future__ import annotations

from copy import deepcopy
from typing import Any

import numpy as np


def merge_chunks(
    q: np.ndarray,
    states: list[dict[str, Any]],
    counts: np.ndarray,
    updates: list[dict[str, Any]],
) -> dict[str, Any]:
    """Append accepted samples within existing histories and add eligible new ones.

    Args:
        q: Immutable canonical coordinates, already discarded once.
        states: Unique source-bound canonical states.
        counts: Canonical frame count per state.
        updates: Native-validated additions; existing additions are never discarded.

    Returns:
        Unique state inventory and complete count-closed coordinate pool.
    """
    if len(states) != len(counts) or counts.sum() != len(q):
        raise ValueError("Canonical count closure failed")
    ids = [s["state_id"] for s in states]
    if len(set(ids)) != len(ids) or len({u["state_id"] for u in updates}) != len(
        updates
    ):
        raise ValueError("Duplicate history identity")
    result = deepcopy(states)
    chunks = list(np.split(q, np.cumsum(counts)[:-1]))
    for update in updates:
        values = np.asarray(update["q"])
        if (
            values.ndim != 2
            or values.shape[1] != 3
            or len(values) == 0
            or not np.isfinite(values).all()
        ):
            raise ValueError(
                "Require finite nonempty accepted three-coordinate samples"
            )
        identity = update["state_id"]
        if identity in ids:
            index = ids.index(identity)
            if result[index]["bias"] != update["bias"] or update["new_history"]:
                raise ValueError("Continuation bias or identity changed")
            chunks[index] = np.concatenate([chunks[index], values])
            result[index].update(
                retained_frames=len(chunks[index]),
                production_horizon_ps=update["production_horizon_ps"],
                prefix_replacement=True,
            )
        else:
            if not update["new_history"]:
                raise ValueError("Continuation absent from canonical parent")
            ids.append(identity)
            result.append(
                {k: v for k, v in update.items() if k not in ["q", "new_history"]}
            )
            result[-1].update(retained_frames=len(values), discard_once_ps=5)
            chunks.append(values)
    output = np.concatenate(chunks)
    sizes = np.array([len(x) for x in chunks])
    if sizes.sum() != len(output) or any(
        s["retained_frames"] != n for s, n in zip(result, sizes, strict=True)
    ):
        raise ValueError("Merged count closure failed")
    return dict(q=output, counts=sizes, states=result)
