"""Validate explicit matched original-parent cohorts and seed assignments."""

from __future__ import annotations

from typing import Any

LEGACY_SEEDS = (20261126, 20261127)
LEGACY_CANDIDATES = {"WT", "relay_prot101_03", "relay_prot101_06"}
ORIGINAL_PARENTS = {f"relay_prot101_{index:02d}" for index in range(1, 13)}


def matched_seeds(plan: dict[str, Any]) -> tuple[int, int]:
    """Require two positive integer seeds and any declared freshness inventory.

    Args:
        plan: Explicit prediction plan with seeds and optional matched_comparison.

    Returns:
        The ordered matched seed pair.
    """
    seeds = plan["seeds"]
    if (
        not isinstance(seeds, list)
        or len(seeds) != 2
        or any(type(seed) is not int or seed <= 0 for seed in seeds)
        or len(set(seeds)) != 2
    ):
        raise ValueError("Require two distinct positive integer matched seeds")
    if "matched_comparison" in plan:
        previous = plan["matched_comparison"]["previous_seeds"]
        if (
            not isinstance(previous, list)
            or not previous
            or any(type(seed) is not int or seed <= 0 for seed in previous)
            or len(set(previous)) != len(previous)
        ):
            raise ValueError("Explicit nonempty distinct previous_seeds required")
        if set(seeds) & (set(previous) | set(LEGACY_SEEDS)):
            raise ValueError("Matched seeds must be fresh against previous_seeds")
    elif tuple(seeds) != LEGACY_SEEDS:
        raise ValueError("New seeds require explicit matched_comparison metadata")
    return seeds[0], seeds[1]


def comparison_matrix(
    plan: dict[str, Any],
) -> tuple[tuple[str, ...], tuple[int, int], tuple[str, str]]:
    """Validate a WT plus two original-parent comparison and its GPU allocation.

    Args:
        plan: Prediction plan; new comparisons declare matched_comparison with
            candidate_names and previous_seeds. Eligibility remains subject to
            the independently qualified candidate protection/provenance gates.

    Returns:
        Candidate names, ordered seeds and the two reserved design GPU UUIDs.
    """
    names = tuple(item["candidate"] for item in plan["candidates"])
    if (
        len(names) != 3
        or len(set(names)) != 3
        or "WT" not in names
        or not (set(names) - {"WT"}) <= ORIGINAL_PARENTS
    ):
        raise ValueError("Require exactly WT and two distinct original-parent designs")
    seeds = matched_seeds(plan)
    if "matched_comparison" in plan:
        declared = plan["matched_comparison"]["candidate_names"]
        if not isinstance(declared, list) or declared != list(names):
            raise ValueError(
                "Explicit candidate_names must match prediction candidates"
            )
    elif set(names) != LEGACY_CANDIDATES or seeds != LEGACY_SEEDS:
        raise ValueError("New comparison requires explicit matched_comparison metadata")
    designs = [item for item in plan["candidates"] if item["candidate"] != "WT"]
    gpus = tuple(item["gpu_uuid"] for item in designs)
    if (
        any(not isinstance(gpu, str) or not gpu.strip() for gpu in gpus)
        or len(set(gpus)) != 2
    ):
        raise ValueError("Require two distinct reserved GPU UUIDs")
    if plan["candidates"][names.index("WT")]["gpu_uuid"] not in gpus:
        raise ValueError("WT must use one of the two reserved GPU UUIDs")
    return names, seeds, (gpus[0], gpus[1])


def worker_queues(
    names: tuple[str, ...], seeds: tuple[int, int]
) -> tuple[tuple[tuple[str, int], ...], ...]:
    """Pair every candidate with both seeds across two balanced worker queues.

    Args:
        names: Validated candidate names in declared plan order.
        seeds: Validated matched seed pair.

    Returns:
        Two queues containing three disjoint cases each.
    """
    return tuple(
        tuple((name, seeds[(worker + index) % 2]) for index, name in enumerate(names))
        for worker in range(2)
    )
