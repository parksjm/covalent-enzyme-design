"""Canonical exact replacement, inventory, and follower gate regression tests."""

from copy import deepcopy
from pathlib import Path

import numpy as np
import pytest

import canonical_merge as cm
import canonical_follow as cf


def pool(logical: str = "replace", n: int = 100, horizon: int = 10) -> dict:
    """Create one explicit native-like state with a deterministic coordinate prefix."""
    return dict(
        q=np.arange(n * 3).reshape(n, 3).astype(float),
        counts=np.array([n]),
        states=[
            dict(
                state_id=logical,
                retained_frames=n,
                bias={"k": 25},
                source_lineage={"seed": 7},
                discard_once_ps=5,
                production_horizon_ps=horizon,
            )
        ],
        proofs=[dict(state_id=logical, source_sha256={logical: "a"})],
        config=dict(temperature_K=300, physical_hamiltonian_sha256="h"),
    )


def test_preserve_old_and_replace_exact_prefix() -> None:
    baseline = pool()
    baseline["states"].insert(
        0, dict(baseline["states"][0], state_id="old", retained_frames=100)
    )
    baseline["counts"] = np.array([100, 100])
    baseline["q"] = np.concatenate([np.ones((100, 3)), baseline["q"]])
    result = cm.merge(baseline, [pool(n=200, horizon=15), pool("new")], {"replace"})
    assert result["counts"].tolist() == [100, 200, 100]
    assert result["states"][0] == baseline["states"][0]
    assert np.array_equal(result["q"][:100], baseline["q"][:100])
    assert result["replacements"][0]["exact_prefix_equal"]


@pytest.mark.parametrize(
    "fault",
    [
        "q",
        "bias",
        "source_lineage",
        "discard_once_ps",
        "proof",
        "horizon",
        "closure",
        "nan",
        "duplicate",
        "inventory",
        "source_duplicate",
        "proof_identity",
    ],
)
def test_reject_invalid_replacements(fault: str) -> None:
    baseline, update = pool(), pool(n=200, horizon=15)
    replacements, updates = {"replace"}, [update]
    if fault == "q":
        update["q"][1, 1] += 1e-12
    elif fault in ("bias", "source_lineage"):
        update["states"][0][fault] = {}
    elif fault == "discard_once_ps":
        update["states"][0][fault] = 0
    elif fault == "proof":
        update["proofs"][0]["source_sha256"] = {"changed": "b"}
    elif fault == "horizon":
        update["states"][0]["production_horizon_ps"] = 20
    elif fault == "closure":
        update["counts"][0] = 199
    elif fault == "nan":
        update["q"][0, 0] = np.nan
    elif fault == "duplicate":
        updates.append(deepcopy(update))
    elif fault == "inventory":
        replacements = set()
    elif fault == "source_duplicate":
        update["proofs"].append(deepcopy(update["proofs"][0]))
    elif fault == "proof_identity":
        update["proofs"][0]["state_id"] = "wrong"
    with pytest.raises(ValueError):
        cm.merge(baseline, updates, replacements)


def test_assemble_native_config_and_normalization(
    tmp_path: Path, monkeypatch: pytest.MonkeyPatch
) -> None:
    baseline = pool()
    monkeypatch.setattr(cm, "read", lambda p: baseline)
    np.savez(tmp_path / "weights.npz", q=baseline["q"], counts=baseline["counts"])
    native = pool(n=200, horizon=15)
    monkeypatch.setattr(cm, "collect", lambda *a: deepcopy(native))
    worker = (baseline["config"], {}, tmp_path)
    result = cm.assemble([("replace", worker)], {"replace": 15}, tmp_path, {"replace"})
    assert result["states"][0]["physical_source_base"] == str(tmp_path)
    with pytest.raises(ValueError, match="horizons"):
        cm.assemble([("replace", worker)], {}, tmp_path, {"replace"})
    with pytest.raises(ValueError, match="configuration"):
        cm.assemble(
            [("replace", (dict(baseline["config"], temperature_K=301), {}, tmp_path))],
            {"replace": 15},
            tmp_path,
            {"replace"},
        )


def selection() -> tuple[list, dict, dict]:
    """Return explicit mandatory and optional canonical inventory."""
    return (
        [(k, ()) for k in ("r", "a", "optional")],
        dict(r=15, a=10, optional=15),
        dict(
            replacement_ids=["r"],
            activation_ids=["a"],
            inventory_ids=["r", "a", "optional"],
        ),
    )


def test_mixed_horizons_and_all_eligible() -> None:
    bound, horizons, config = selection()
    chosen, exact = cf.select(bound, horizons, config, False)
    assert chosen == bound
    assert exact == horizons
    assert cf.select(bound, horizons, config, True) == ([], {})
    assert cf.select(bound, dict(horizons, a=15), config, True)[0] == bound
    assert cf.select(bound, dict(horizons, r=10), config, False) == ([], {})
    assert cf.select(bound, dict(horizons, a=5), config, False) == ([], {})
    with pytest.raises(ValueError):
        cf.select(bound[:-1], horizons, config, False)
    with pytest.raises(ValueError):
        cf.select(bound, {}, config, False)


def test_publish_acceptance_and_no_overwrite(tmp_path: Path) -> None:
    checkpoint, plots = tmp_path / "checkpoint", tmp_path / "plots"
    checkpoint.mkdir()
    cf.write(checkpoint / "acceptance.json", dict(process_complete=False))
    with pytest.raises(ValueError):
        cf.publish(checkpoint, plots, "test")
    cf.write(checkpoint / "acceptance.json", dict(process_complete=True))
    cf.write(checkpoint / "request.json", {"frozen_sha256": {}})
    cf.write(checkpoint / "point.json", {"states": 1, "frames": 100})
    (checkpoint / "weights.npz").write_bytes(b"weights")
    (checkpoint / "plot.png").write_bytes(b"image")
    cf.publish(checkpoint, plots, "test")
    assert (plots / "canonical_test_plot.png").read_bytes() == b"image"
    with pytest.raises(ValueError):
        cf.publish(checkpoint, plots, "test")


def test_cycle_real_control_flow(
    tmp_path: Path, monkeypatch: pytest.MonkeyPatch
) -> None:
    bound, horizons, config = selection()
    config.update(
        pinned_sha256={},
        collector_results=str(tmp_path / "upstream"),
        output=str(tmp_path / "out"),
        frozen=str(tmp_path / "frozen"),
        plots=str(tmp_path / "plots"),
    )
    Path(config["output"]).mkdir()
    monkeypatch.setattr(cf, "verify_pins", lambda x: None)
    monkeypatch.setattr(cf, "bindings", lambda *a: bound)
    monkeypatch.setattr(cf, "progress", lambda *a: ([], horizons))
    original_read = cf.read
    monkeypatch.setattr(
        cf,
        "read",
        lambda p: {"config": {}} if p.name == "sources.json" else original_read(p),
    )
    monkeypatch.setattr(cf, "journal", lambda *a: None)
    assert cf.cycle(config, set()) == set()
    gate = Path(config["collector_results"]) / "activation_10ps"
    gate.mkdir(parents=True)
    cf.write(gate / "acceptance.json", dict(process_complete=False))
    with pytest.raises(ValueError, match="Upstream"):
        cf.cycle(config, set())
    cf.write(gate / "acceptance.json", dict(process_complete=True))
    data = dict(pool(), replacements=[{}], bootstrap_eligible=False)
    monkeypatch.setattr(cf, "assemble", lambda *a: data)

    def writer(
        data: dict,
        selected: list,
        exact: dict,
        frozen: Path,
        target: Path,
        conditional_ci: bool,
    ) -> None:
        target.mkdir()
        cf.write(target / "acceptance.json", dict(process_complete=True))
        cf.write(target / "request.json", {"frozen_sha256": {}})
        cf.write(target / "point.json", {"states": 1, "frames": 100})
        (target / "weights.npz").write_bytes(b"weights")

    monkeypatch.setattr(cf, "write_checkpoint", writer)
    assert cf.cycle(config, set()) == {"activation10"}
    monkeypatch.setattr(cf, "progress", lambda *a: (["failure"], horizons))
    with pytest.raises(ValueError, match="Native failure"):
        cf.cycle(config, set())


def test_main_bounded_completion_and_failures(
    tmp_path: Path, monkeypatch: pytest.MonkeyPatch
) -> None:
    path = tmp_path / "config.json"
    cf.write(path, dict(poll_seconds=1, deadline_hours=1))
    with pytest.raises(ValueError):
        cf.main(path)
    cf.write(
        path, dict(poll_seconds=300, deadline_hours=1, output=str(tmp_path / "result"))
    )
    monkeypatch.setattr(cf, "journal", lambda *a: None)
    monkeypatch.setattr(cf, "cycle", lambda *a: {"activation10", "full15"})
    cf.main(path)
    assert cf.read(tmp_path / "result/status.json")["process_state"] == "complete"
    cf.write(
        path, dict(poll_seconds=300, deadline_hours=1, output=str(tmp_path / "failed"))
    )

    def fail(*args: object) -> set:
        raise RuntimeError("broken source")

    monkeypatch.setattr(cf, "cycle", fail)
    with pytest.raises(RuntimeError):
        cf.main(path)
    assert cf.read(tmp_path / "failed/failure.json")["error_type"] == "RuntimeError"


def test_new_history_cannot_duplicate_untouched_native_source() -> None:
    baseline, update = pool("untouched"), pool("new")
    update["proofs"][0]["source_sha256"] = deepcopy(
        baseline["proofs"][0]["source_sha256"]
    )
    with pytest.raises(ValueError, match="Duplicate physical source"):
        cm.merge(baseline, [update], set())


def test_cycle_full15_requests_matching_ci(
    tmp_path: Path, monkeypatch: pytest.MonkeyPatch
) -> None:
    bound, horizons, config = selection()
    config.update(
        pinned_sha256={},
        collector_results=str(tmp_path / "upstream"),
        output=str(tmp_path / "out"),
        frozen=str(tmp_path / "frozen"),
        plots=str(tmp_path / "plots"),
    )
    Path(config["output"]).mkdir()
    gate = Path(config["collector_results"]) / "production_15ps"
    gate.mkdir(parents=True)
    cf.write(gate / "acceptance.json", dict(process_complete=True))
    monkeypatch.setattr(cf, "verify_pins", lambda x: None)
    monkeypatch.setattr(cf, "bindings", lambda *a: bound)
    monkeypatch.setattr(cf, "progress", lambda *a: ([], dict.fromkeys(horizons, 15)))
    original_read = cf.read
    monkeypatch.setattr(
        cf,
        "read",
        lambda p: {"config": {}} if p.name == "sources.json" else original_read(p),
    )
    monkeypatch.setattr(cf, "journal", lambda *a: None)
    monkeypatch.setattr(
        cf,
        "assemble",
        lambda *a: dict(pool(), replacements=[{}], bootstrap_eligible=True),
    )
    requests = []

    def writer(
        data: dict,
        selected: list,
        exact: dict,
        frozen: Path,
        target: Path,
        conditional_ci: bool,
    ) -> None:
        requests.append((exact, conditional_ci))
        target.mkdir()

    monkeypatch.setattr(cf, "write_checkpoint", writer)
    monkeypatch.setattr(cf, "publish", lambda *a: None)
    assert cf.cycle(config, {"activation10"}) == {"activation10", "full15"}
    assert requests == [(dict.fromkeys(horizons, 15), True)]
