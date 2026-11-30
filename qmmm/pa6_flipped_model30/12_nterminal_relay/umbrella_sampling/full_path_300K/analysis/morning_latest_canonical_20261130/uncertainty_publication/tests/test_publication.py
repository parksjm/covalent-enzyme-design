"""Exercise real rendering and the exact-source safety gate."""

import importlib.util
import json
from pathlib import Path

import numpy as np
import pytest

SPEC = importlib.util.spec_from_file_location(
    "canonical_publication", Path(__file__).parents[1] / "source/publish.py"
)
assert SPEC is not None and SPEC.loader is not None
MODULE = importlib.util.module_from_spec(SPEC)
SPEC.loader.exec_module(MODULE)


def inputs(tmp_path: Path, mismatch: bool = False) -> tuple[Path, Path, Path]:
    """Prepare source-matched data and200 known projected bootstrap profiles."""
    latest, canonical = tmp_path / "latest", tmp_path / "canonical"
    full = canonical / "full15"
    latest.mkdir()
    full.mkdir(parents=True)
    states = [{"state_id": f"history{i}"} for i in range(174)]
    MODULE.write(
        latest / "canonical_sources.json",
        {"states": states, "config": {"s_bin_edges": np.linspace(0, 1, 61).tolist()}},
    )
    q = np.zeros((151200, 3))
    counts = np.array([1900] * 57 + [500] * 65 + [200] * 52)
    np.savez_compressed(latest / "pool.npz", q=q, counts=counts)
    if mismatch:
        q[0, 0] = 0.01
    np.savez_compressed(full / "weights.npz", q=q, counts=counts)
    MODULE.write(
        full / "acceptance.json",
        {"process_complete": True, "conditional_200refit_CI": True},
    )
    projected, intervals = {}, {}
    for name, size in (("BGP", 40), ("hard", 60)):
        pmf = np.arange(size, dtype=float)
        draws = pmf[None, :] + np.linspace(-1, 1, 200)[:, None]
        projected[name] = {"pmf": pmf.tolist(), "ESS": np.ones(size).tolist()}
        intervals[name] = {
            "replicates_pmf": draws.tolist(),
            "lower_95": (pmf - 0.95).tolist(),
            "upper_95": (pmf + 0.95).tolist(),
            "disconnected_replicates": 0,
        }
    MODULE.write(
        full / "point.json",
        {
            "states": 174,
            "frames": 151200,
            "all_states": states,
            "projections": projected,
        },
    )
    MODULE.write(full / "conditional_ci.json", intervals)
    return latest, canonical, tmp_path / "published"


def test_real_render_and_profile_maximum_interval(tmp_path: Path) -> None:
    """Preserve known draw maxima and render actual PNG/PDF artifacts."""
    latest, canonical, output = inputs(tmp_path)
    MODULE.main(latest, canonical, output)
    publication = json.loads((output / "publication.json").read_text())
    assert publication["exact_q_counts_states_equal"] is True
    assert publication["scientific_acceptance"] is False
    bgp = publication["profiles"]["BGP"]
    assert bgp["profile_maximum_kcal_mol"] == 39
    assert bgp["profile_maximum_conditional_95_kcal_mol"] == pytest.approx(
        [38.05, 39.95]
    )
    for suffix in ("png", "pdf"):
        assert (
            output / f"relay_full_path_conditional_CI.{suffix}"
        ).stat().st_size > 1000


def test_reject_mismatched_pool_before_rendering(tmp_path: Path) -> None:
    """A one-coordinate mismatch must prevent transferring uncertainty bands."""
    latest, canonical, output = inputs(tmp_path, mismatch=True)
    with pytest.raises(ValueError, match="Exact canonical q equality failed"):
        MODULE.main(latest, canonical, output)
    assert not output.exists()


@pytest.mark.parametrize(
    ("filename", "field", "value", "message"),
    [
        ("acceptance.json", "process_complete", False, "Require accepted"),
        ("point.json", "frames", 149600, "source gate failed"),
        ("point.json", "all_states", [], "metadata differs"),
    ],
)
def test_reject_invalid_upstream_gate(
    tmp_path: Path, filename: str, field: str, value: object, message: str
) -> None:
    """Reject incomplete fits and metadata mismatches before publication."""
    latest, canonical, output = inputs(tmp_path)
    path = canonical / "full15" / filename
    record = MODULE.read(path)
    record[field] = value
    MODULE.write(path, record)
    with pytest.raises(ValueError, match=message):
        MODULE.main(latest, canonical, output)
    assert not output.exists()


def test_stop_when_canonical_follower_failed(tmp_path: Path) -> None:
    """Do not wait indefinitely after a recorded canonical upstream failure."""
    latest, canonical, output = inputs(tmp_path)
    (canonical / "full15/acceptance.json").unlink()
    MODULE.write(canonical / "failure.json", {"error": "controlled failure"})
    with pytest.raises(RuntimeError, match="Canonical follower failed"):
        MODULE.main(latest, canonical, output)
