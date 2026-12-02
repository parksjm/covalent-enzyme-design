"""Prospective independent stage streams paired between chemical states."""

from __future__ import annotations

import numpy as np

from .hydration_pair_contracts import SEEDS


def stage_seeds(replica: int) -> dict[str, int]:
    """Derive positive Amber seeds with an explicit stable SeedSequence namespace.

    Args:
        replica: Independent replica identity, one or two; chemical state is
            deliberately omitted so retained/removed conditions remain paired.

    Returns:
        The original heating seed and unique equilibration/production seeds.
    """
    if replica not in {1, 2}:
        raise ValueError("Unapproved replica identity")
    result = {"heat": SEEDS[replica - 1]}
    for index, stage in enumerate(
        ("equil", *(f"production_{i:02d}" for i in range(1, 6))), 1
    ):
        value = np.random.SeedSequence([20261202, replica, index]).generate_state(
            1, dtype=np.uint32
        )[0]
        result[stage] = int(value) % 2147483646 + 1
    return result


def matched_seed_map() -> dict[str, dict[str, int]]:
    """Reject collisions across all independent streams before launch."""
    streams = {f"replica_{i:02d}": stage_seeds(i) for i in (1, 2)}
    values = [seed for mapping in streams.values() for seed in mapping.values()]
    if len(values) != len(set(values)) or any(
        not 0 < seed <= 2147483647 for seed in values
    ):
        raise ValueError("Amber random-stream seed collision or invalid range")
    return streams
