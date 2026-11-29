"""Validated state mapping and cache parity for whole-path overlap figures."""

from pathlib import Path
import numpy as np

GROUPS = [
    "main57",
    "old_targets4",
    "activation_grid33",
    "geranium_mixing6",
    "reactant_boundary6",
]


def ordering(states: list[dict], windows: list[dict]) -> tuple[list[int], list[int]]:
    """Join main states to prepared path order and group every supplemental state."""
    ids = [s["state_id"] for s in states]
    if len(ids) != len(set(ids)):
        raise ValueError("Duplicate state IDs")
    lookup = {name: i for i, name in enumerate(ids)}
    main = [lookup[f"main57/{w['label']}"] for w in windows]
    if len(main) != 57 or len(set(main)) != 57:
        raise ValueError("Expected 57 unique original windows")
    ordered = main + [
        i for group in GROUPS[1:] for i, s in enumerate(states) if s["group"] == group
    ]
    if sorted(ordered) != list(range(len(states))):
        raise ValueError("State permutation duplicates or omits states")
    return ordered, main


def short_label(state: dict) -> str:
    """Return a compact label retaining an unambiguous matrix-index identity."""
    name = state["window"]
    if state["group"] == "main57":
        return ("A" if name.startswith("activation") else "D") + name.rsplit("_", 1)[1]
    return (
        name.replace("activation_support_", "G")
        .replace("activation_boundary_", "B")
        .replace("activation_", "A")
        .replace("delivery_", "D")
        .replace("original_es", "orig")
        .replace("dominant_es", "dom")
    )


def cache_parity(point: dict, sources: dict, overlap: np.ndarray, source: Path) -> dict:
    """Reconstruct directed overlap from cached fit and accepted native biases."""
    with np.load(source / "weights.npz") as cache:
        q, counts, f_k = (cache[k] for k in ("q", "counts", "f_k"))
    np.testing.assert_array_equal(counts, point["counts"])
    np.testing.assert_array_equal(f_k, point["f_k"])
    assert len(q) == point["frames"] == int(counts.sum())
    feature_index = {"q_acyl": 0, "q_act": 1, "q_del": 2}
    beta = 1 / (0.00198720425864083 * sources["config"]["temperature_K"])
    gram = np.zeros_like(overlap)
    for start in range(0, len(q), 5000):
        block = q[start : start + 5000]
        u = np.empty((len(block), len(counts)))
        for i, state in enumerate(sources["states"]):
            bias = state["bias"]
            delta = (
                block[:, [feature_index[n] for n in bias["feature_names"]]]
                - bias["centers_A"]
            )
            if np.max(np.abs(delta)) > bias["outer_extent_A"]:
                raise ValueError("Outside native harmonic extent")
            u[:, i] = beta * np.sum(
                np.array(bias["force_constants"]) * delta**2, axis=1
            )
        logits = np.log(counts) + f_k - u
        maximum = logits.max(axis=1)
        logden = maximum + np.log(np.exp(logits - maximum[:, None]).sum(axis=1))
        weights = np.exp(f_k - u - logden[:, None])
        gram += weights.T @ weights
    reconstructed = gram * counts[None, :]
    error = float(np.max(np.abs(reconstructed - overlap)))
    np.testing.assert_allclose(reconstructed, overlap, rtol=2e-6, atol=2e-8)
    return {"maximum_absolute_overlap_error": error, "fit_refitted": False}
