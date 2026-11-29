"""Exercise bounded grid, paired starts and collision rejection."""

import copy
import importlib.util
from pathlib import Path

import pytest

SPEC = importlib.util.spec_from_file_location(
    "attack_tail", Path(__file__).with_name("prepare_attack_tail.py")
)
MODULE = importlib.util.module_from_spec(SPEC)
SPEC.loader.exec_module(MODULE)


def fixtures() -> tuple[dict, dict]:
    """Return minimal distinct chemical-source metadata."""
    config = dict(
        centers_A=[[a, q] for a in [-2.3, -2.6] for q in [-1.0, -0.8, -0.6]],
        initial_seed=2030130000,
    )
    parent = dict(
        windows=[
            dict(
                source_lineage=dict(start_kind=k),
                source_restart=k,
                source_restart_sha256=k,
                validation={},
            )
            for k in MODULE.KINDS
        ]
    )
    return config, parent


@pytest.mark.parametrize("size", [4, 6])
def test_explicit_grid_and_unique_histories(size: int) -> None:
    config, parent = fixtures()
    if size == 4:
        config["centers_A"] = [c for c in config["centers_A"] if c[1] != -0.8]
    rows = MODULE.build_targets(config, parent, set())
    assert len(rows) == 2 * size
    assert len({r["label"] for r in rows}) == 2 * size
    assert len({r["initial_ig"] + s for r in rows for s in range(8)}) == 16 * size
    assert all(r["feature_names"] == ["q_acyl", "q_act"] and r["k"] == 25 for r in rows)


@pytest.mark.parametrize(
    "kind", ["duplicate", "bad_center", "one_attack", "seed", "shape", "count"]
)
def test_invalid_grid(kind: str) -> None:
    config, _ = fixtures()
    if kind == "duplicate":
        config["centers_A"][0] = config["centers_A"][1]
    if kind == "bad_center":
        config["centers_A"][0] = [-2.0, -1.0]
    if kind == "one_attack":
        config["centers_A"] = [[-2.3, q] for q in [-1.0, -0.8, -0.6, -0.4]]
    if kind == "seed":
        config["initial_seed"] = 1
    if kind == "shape":
        config["centers_A"][0] = [-2.3]
    if kind == "count":
        config["centers_A"] = []
    with pytest.raises(ValueError):
        MODULE.validate_config(config)


def test_duplicate_structure_and_used_seeds_rejected() -> None:
    config, parent = fixtures()
    with pytest.raises(ValueError, match="collision"):
        MODULE.build_targets(config, parent, {2030130007})
    duplicate = copy.deepcopy(parent)
    duplicate["windows"][1]["source_restart_sha256"] = "original_es"
    with pytest.raises(ValueError, match="different source"):
        MODULE.build_targets(config, duplicate, set())
