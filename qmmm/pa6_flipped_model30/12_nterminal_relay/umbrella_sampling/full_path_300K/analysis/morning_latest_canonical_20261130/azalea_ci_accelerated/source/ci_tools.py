"""Exact task and aggregation protocol from the frozen paired bootstrap."""

from datetime import datetime, timezone
import hashlib
import json
from pathlib import Path

import numpy as np


def write(path: Path, data: dict) -> None:
    """Retain a JSON state with unsupported values explicitly null."""
    path.write_text(json.dumps(data, indent=2, allow_nan=False) + "\n")


def sha(path: Path) -> str:
    """Hash one manifest-listed file."""
    return hashlib.sha256(path.read_bytes()).hexdigest()


def now() -> str:
    """Return an unambiguous UTC observation time."""
    return datetime.now(timezone.utc).isoformat()


def tasks() -> list[tuple[int, int]]:
    """Return the unchanged200 seeded5ps-block tasks in their original order."""
    return [
        (100, int(seed))
        for seed in np.random.SeedSequence(20261127).generate_state(200)
    ]


def aggregate(draws: list, names: list[str]) -> dict:
    """Apply the frozen estimator's exact pointwise conditional95% aggregation."""
    result = {}
    for name in names:
        values = np.asarray([d[0][name] for d in draws])
        support = np.isfinite(values).mean(axis=0)
        lower = np.full(values.shape[1], np.nan)
        upper = lower.copy()
        full = support == 1
        if full.any():
            lower[full], upper[full] = np.percentile(
                values[:, full], [2.5, 97.5], axis=0
            )
        result[name] = dict(
            lower_95=np.where(np.isfinite(lower), lower, None).tolist(),
            upper_95=np.where(np.isfinite(upper), upper, None).tolist(),
            support_fraction=support.tolist(),
            replicates_pmf=np.where(np.isfinite(values), values, None).tolist(),
            disconnected_replicates=sum(not d[1] for d in draws),
            scope="Pointwiseconditional95%;notsimultaneousorconvergenceproof",
        )
    return result
