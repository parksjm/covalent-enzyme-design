"""Prove an unfinished unrelated history cannot delay the activation diagnostic."""

import json
from pathlib import Path
from unittest.mock import Mock

import pytest

import recovery_monitor as monitor


def test_early_activation_independent_of_full52(
    tmp_path: Path, monkeypatch: pytest.MonkeyPatch
) -> None:
    """Include context once and run paired activation while a late source remains0ps."""
    rows = ["activation_04_OG1", "activation_04_Nalpha", "context", "late"]
    bound = [(label, ({}, dict(label=label), tmp_path)) for label in rows]
    cfg = dict(
        poll_seconds=300,
        deadline_hours=1,
        output=str(tmp_path / "out"),
        pinned_sha256={},
        registry="registry",
        frozen="baseline",
        activation_labels=rows[:2],
        activation_context_labels=["context"],
    )
    path = tmp_path / "config.json"
    path.write_text(json.dumps(cfg))
    monkeypatch.setattr(monitor, "read", lambda p: cfg if p == path else {})
    monkeypatch.setattr(monitor, "digest", lambda p: "fixed")
    for name in ("journal", "verify_pins", "mirror"):
        monkeypatch.setattr(monitor, name, lambda *a: None)
    monkeypatch.setattr(monitor, "validate_baseline", lambda *a: {})
    monkeypatch.setattr(monitor, "bindings", lambda *a: bound)
    monkeypatch.setattr(
        monitor,
        "progress",
        lambda *a: ([], dict(zip(rows, [10, 10, 10, 0], strict=True))),
    )
    checkpoint = Mock()
    monkeypatch.setattr(monitor, "checkpoint", checkpoint)
    clock = iter([0, 1, 4000])
    monkeypatch.setattr(monitor.time, "monotonic", lambda: next(clock))
    monkeypatch.setattr(monitor.time, "sleep", lambda s: None)
    with pytest.raises(TimeoutError):
        monitor.main(path)
    assert checkpoint.call_count == 1
    assert [k for k, _ in checkpoint.call_args.args[0]] == ["context", *rows[:2]]
    assert checkpoint.call_args.kwargs["conditional_ci"] is False
