"""Check logical continuity, fail-closed overlays, subset gates and point-only fits."""

import json
from pathlib import Path
from unittest.mock import Mock

import numpy as np
import pytest

import recovery_checkpoint as fits
import recovery_io as io
import recovery_monitor as monitor


def save(path: Path, value: dict) -> None:
    """Write a small deterministic test JSON object."""
    path.parent.mkdir(parents=True, exist_ok=True)
    path.write_text(json.dumps(value))


def test_logical_overlay_and_progress(
    tmp_path: Path, monkeypatch: pytest.MonkeyPatch
) -> None:
    """Changed physical roots preserve original logical identities and failures."""
    original, new = tmp_path / "joint_controls", tmp_path / "handoff"
    row = {"label": "activation_04_OG1"}
    cfg = dict(
        deployments=[
            dict(
                local_prepared=str(original / "prepared.json"),
                labels=[row["label"]],
                destination_base=str(new),
            )
        ]
    )
    monkeypatch.setattr(io, "validate_deployment", lambda c: {})
    monkeypatch.setattr(io, "plans", lambda r, ref: [({}, row, original)])
    bound = io.bindings(cfg, {})
    assert bound[0][0] == "joint_controls/activation_04_OG1"
    assert bound[0][1][2] == new
    monkeypatch.setattr(
        io, "inventories", lambda w, r: ([], [{"failure": 1}], {"physical": 10})
    )
    failed, progress = io.progress(bound, {})
    assert progress == {bound[0][0]: 10}
    assert failed[0]["logical_state_id"] == bound[0][0]
    monkeypatch.setattr(io, "inventories", lambda w, r: ([], [], {}))
    with pytest.raises(ValueError, match="exactly one"):
        io.progress(bound, {})
    cfg["deployments"][0]["destination_base"] = "relative"
    with pytest.raises(ValueError, match="Absolute"):
        io.bindings(cfg, {})


def test_physical_alias_fails(tmp_path: Path, monkeypatch: pytest.MonkeyPatch) -> None:
    """Two logical histories cannot silently reuse one physical native history."""
    a, b, dest = (tmp_path / x for x in ("a", "b", "dest"))
    row = {"label": "same"}
    config = dict(
        deployments=[
            dict(
                local_prepared=str(p / "prepared.json"),
                labels=["same"],
                destination_base=str(dest),
            )
            for p in (a, b)
        ]
    )
    monkeypatch.setattr(io, "validate_deployment", lambda c: {})
    monkeypatch.setattr(io, "plans", lambda r, ref: [({}, row, p) for p in (a, b)])
    with pytest.raises(ValueError, match="alias"):
        io.bindings(config, {})


def test_mirror_explicit_target(
    tmp_path: Path, monkeypatch: pytest.MonkeyPatch
) -> None:
    """Handoff return never targets the original failed history or cohort config."""
    target = tmp_path / "new"
    dep = dict(
        destination_base=str(target),
        labels=["activation_04_OG1"],
        remote_prepared="/remote/handoff/prepared.json",
        host="azalea",
        ssh_args=["-o", "StrictHostKeyChecking=yes"],
    )
    monkeypatch.setattr(io, "validate_deployment", lambda c: {})
    fetch, run = Mock(), Mock()
    monkeypatch.setattr(io, "fetch_remote_config", fetch)
    monkeypatch.setattr(io.subprocess, "run", run)
    with pytest.raises(ValueError, match="Provision"):
        io.mirror(dict(deployments=[dep]))
    (target / dep["labels"][0]).mkdir(parents=True)
    io.mirror(dict(deployments=[dep]))
    command = run.call_args.args[0]
    assert command[-1] == str(target / dep["labels"][0]) + "/"
    assert command[-2] == "azalea:/remote/handoff/activation_04_OG1/"
    assert "--exclude=prepared.json" in command and "--delete" not in command
    dep["destination_base"] = "relative"
    with pytest.raises(ValueError, match="Absolute"):
        io.mirror(dict(deployments=[dep]))


@pytest.fixture
def pair(tmp_path: Path) -> list[tuple[str, tuple]]:
    """Declare the two native starts of one activation center."""
    return [
        (
            f"joint_controls/activation_04_{s}",
            ({}, {"label": f"activation_04_{s}"}, tmp_path),
        )
        for s in ("OG1", "Nalpha")
    ]


def test_activation_gate(pair: list) -> None:
    """Both starts must be accepted; unrelated late histories cannot delay the gate."""
    labels = [w[1]["label"] for _, w in pair]
    horizons = {logical: 10 for logical, _ in pair}
    horizons["unrelated_late"] = 0
    assert monitor.eligible_activation(pair, horizons, labels) == pair
    horizons[pair[0][0]] = 5
    assert monitor.eligible_activation(pair, horizons, labels) == []
    for bad in (
        [],
        [labels[0]],
        labels + labels,
        ["bridge_04_OG1"],
        ["activation_invalid"],
    ):
        with pytest.raises(ValueError):
            monitor.eligible_activation(pair, horizons, bad)
    with pytest.raises(ValueError, match="absent"):
        monitor.eligible_activation(pair[:1], horizons, labels)


@pytest.fixture
def frozen(tmp_path: Path) -> Path:
    """Provide one accepted historical state with two retained5ps chunks."""
    root = tmp_path / "baseline"
    root.mkdir()
    save(
        root / "sources.json",
        dict(states=[dict(state_id="old", retained_frames=200)], config={}),
    )
    np.savez(root / "weights.npz", q=np.zeros((200, 3)), counts=np.array([200]))
    return root


def native(worker: list, reference: dict, horizon: int) -> dict:
    """Represent validated collector output with distinct immutable source blocks."""
    label = worker[0][1]["label"]
    n = (horizon - 5) * 20
    return dict(
        q=np.zeros((n, 3)),
        counts=np.array([n]),
        states=[dict(state_id=f"physical/{label}", retained_frames=n)],
        proofs=[dict(source_sha256={"native": label}, state_id=label)],
    )


def test_mixed_assembly(
    frozen: Path, pair: list, monkeypatch: pytest.MonkeyPatch
) -> None:
    """Unequal explicit horizons retain every eligible frame and canonical state ID."""
    monkeypatch.setattr(fits, "collect", native)
    horizons = {pair[0][0]: 10, pair[1][0]: 15}
    data = fits.assemble(pair, horizons, frozen)
    assert data["counts"].tolist() == [200, 100, 200]
    assert [s["state_id"] for s in data["states"]] == ["old", *horizons]
    assert data["states"][1]["physical_state_id"].startswith("physical/")
    with pytest.raises(ValueError, match="horizon"):
        fits.assemble(pair, {}, frozen)
    with pytest.raises(ValueError, match="Duplicate native"):
        fits.assemble([pair[0], pair[0]], {pair[0][0]: 10}, frozen)
    source = json.loads((frozen / "sources.json").read_text())
    source["states"][0]["retained_frames"] = 201
    save(frozen / "sources.json", source)
    with pytest.raises(ValueError, match="baseline"):
        fits.assemble(pair, horizons, frozen)


def test_duplicate_logical_state_fails(
    frozen: Path, pair: list, monkeypatch: pytest.MonkeyPatch
) -> None:
    """Different physical blocks cannot claim the same historical logical identity."""
    monkeypatch.setattr(fits, "collect", native)
    changed = [("old", pair[0][1])]
    with pytest.raises(ValueError, match="unique"):
        fits.assemble(changed, {"old": 10}, frozen)


def test_history_dominance() -> None:
    """Dominance sums per history rather than mistaking many correlated frames for support."""
    data = dict(counts=np.array([2, 2]))
    defs = dict(
        x=dict(
            values=np.array([0.1, 0.1, 0.1, 1.1]),
            edges=np.arange(4),
            mask=np.ones(4, bool),
        )
    )
    result = fits.history_dominance(data, defs, np.log([0.2, 0.3, 0.1, 0.4]))["x"]
    assert result == pytest.approx([5 / 6, 1, None], nan_ok=True)
    defs["x"]["values"][-1] = 3
    assert (
        fits.history_dominance(data, defs, np.log([0.2, 0.3, 0.1, 0.4]))["x"][-1] == 1
    )
    defs["x"]["values"][-1] = 3.1
    with pytest.raises(ValueError, match="outside declared"):
        fits.history_dominance(data, defs, np.log([0.2, 0.3, 0.1, 0.4]))


@pytest.mark.parametrize("ci,connected", [(False, True), (True, True), (False, False)])
def test_checkpoint_outputs(
    frozen: Path, pair: list, monkeypatch: pytest.MonkeyPatch, ci: bool, connected: bool
) -> None:
    """Point fits stay point-only; CI and disconnected gates are explicit."""
    monkeypatch.setattr(fits, "collect", native)
    n = 600 if ci else 400
    report = dict(connected=connected, f_k=[0, 0, 0])
    monkeypatch.setattr(
        fits, "point", lambda data: (report, {}, np.zeros((3, n)), np.zeros(n))
    )
    plot, bootstrap = Mock(), Mock(return_value={"conditional": True})
    monkeypatch.setattr(fits, "plot_report", plot)
    monkeypatch.setattr(fits, "paired_bootstrap", bootstrap)
    monkeypatch.setattr(fits, "physical_surface", lambda q, lw: {})
    monkeypatch.setattr(fits, "plot_physical", lambda *a: None)
    monkeypatch.setattr(fits, "native_pairs", lambda *a: {"pairs": {}})
    monkeypatch.setattr(fits, "plot_full_path", lambda *a: None)
    output = frozen.parent / "fit"
    horizons = {logical: 15 if ci else 10 for logical, _ in pair}
    if not connected:
        with pytest.raises(ValueError, match="disconnected"):
            fits.checkpoint(pair, horizons, frozen, output)
        assert not (output / "acceptance.json").exists()
    else:
        fits.checkpoint(pair, horizons, frozen, output, conditional_ci=ci)
        assert bootstrap.called == ci
        gate = json.loads((output / "scientific_gates.json").read_text())
        assert not gate["scientific_acceptance"]
        assert (output / "conditional_ci.json").exists() == ci
    if not ci:
        with pytest.raises(ValueError, match="two retained"):
            fits.checkpoint(
                pair, horizons, frozen, output.parent / "no_ci", conditional_ci=True
            )


@pytest.mark.parametrize("mode", ["complete", "failure", "changed", "timeout"])
def test_monitor(
    tmp_path: Path, pair: list, monkeypatch: pytest.MonkeyPatch, mode: str
) -> None:
    """Collector starts activation early and fails closed on source/native/time limits."""
    cfg = dict(
        poll_seconds=300,
        deadline_hours=1,
        output=str(tmp_path / "out"),
        pinned_sha256={},
        registry="registry",
        frozen="baseline",
        activation_labels=[w[1]["label"] for _, w in pair],
        activation_context_labels=[],
    )
    path = tmp_path / "config.json"
    save(path, cfg)
    monkeypatch.setattr(monitor, "read", lambda p: cfg if p == path else {})
    monkeypatch.setattr(
        monitor,
        "digest",
        lambda p: (
            "changed" if mode == "changed" and (tmp_path / "out").exists() else "fixed"
        ),
    )
    for name in ("journal", "verify_pins", "mirror"):
        monkeypatch.setattr(monitor, name, lambda *a: None)
    monkeypatch.setattr(monitor, "validate_baseline", lambda *a: {})
    monkeypatch.setattr(monitor, "bindings", lambda *a: pair)
    monkeypatch.setattr(
        monitor,
        "progress",
        lambda *a: (
            [{"bad": True}] if mode == "failure" else [],
            {k: 15 for k, _ in pair},
        ),
    )
    checkpoint = Mock()
    monkeypatch.setattr(monitor, "checkpoint", checkpoint)
    clock = iter([0, 4000] if mode == "timeout" else [0, 1])
    monkeypatch.setattr(monitor.time, "monotonic", lambda: next(clock))
    if mode == "complete":
        monitor.main(path)
        assert checkpoint.call_count == 3
        assert checkpoint.call_args_list[0].args[3].name == "activation_10ps"
    else:
        with pytest.raises((ValueError, TimeoutError)):
            monitor.main(path)
        assert not checkpoint.called
    assert json.loads((tmp_path / "out/monitor_status.json").read_text())["status"] == (
        "completed" if mode == "complete" else "failed"
    )
