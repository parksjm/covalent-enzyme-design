"""Behavior tests for bounded monitoring, registry identity and terminal failures."""

import json
from pathlib import Path

import pytest

import monitor as m


def test_registry_and_transport(
    tmp_path: Path, monkeypatch: pytest.MonkeyPatch
) -> None:
    """Registry grouping is explicit and transport excludes large trajectory files."""
    workers = [
        dict(prepared="/one/prepared.json", prepared_sha256="a", label=str(i))
        for i in range(20)
    ]
    registry = tmp_path / "registry.json"
    registry.write_text(
        json.dumps(dict(host="azalea", total_workers=20, workers=workers))
    )
    result = m.normalize_registry(registry)
    assert result["expected_workers"] == 20 and result["cohorts"][0]["workers"] == 20
    commands = []
    monkeypatch.setattr(m.subprocess, "run", lambda cmd, **kw: commands.append(cmd))
    m.mirror(result)
    assert "--exclude" in commands[0] and "*.nc" not in commands[0]
    m.journal("intent", "test")
    assert "--permission-mode" in commands[1]
    workers[1]["prepared_sha256"] = "b"
    registry.write_text(
        json.dumps(dict(host="azalea", total_workers=20, workers=workers))
    )
    with pytest.raises(ValueError, match="conflicting"):
        m.normalize_registry(registry)
    workers[1]["prepared_sha256"] = "a"
    registry.write_text(
        json.dumps(dict(host="azalea", total_workers=19, workers=workers))
    )
    with pytest.raises(ValueError, match="size"):
        m.normalize_registry(registry)


@pytest.mark.parametrize("failure", [False, True])
def test_completion_or_native_failure(
    tmp_path: Path, monkeypatch: pytest.MonkeyPatch, failure: bool
) -> None:
    """One native failure stops the collector;24complete workers produce exactly2fits."""
    frozen = tmp_path / "frozen"
    frozen.mkdir()
    (frozen / "sources.json").write_text(json.dumps(dict(config={})))
    registry = tmp_path / "initial.json"
    registry.write_text("{}")
    config = tmp_path / "config.json"
    config.write_text(
        json.dumps(
            dict(
                frozen=str(frozen),
                initial_registry=str(registry),
                final_registry=str(tmp_path / "not_yet.json"),
                deadline_hours=72,
                poll_seconds=300,
                frozen_sha256={},
                pinned_source_sha256={},
            )
        )
    )
    monkeypatch.setattr(m, "WORK", tmp_path)
    monkeypatch.setattr(m, "journal", lambda *args: None)
    monkeypatch.setattr(m, "mirror", lambda *args: None)
    monkeypatch.setattr(
        m,
        "normalize_registry",
        lambda p: dict(
            expected_workers=24,
            registry_path=str(registry),
            registry_sha256=m.digest(registry),
        ),
    )
    monkeypatch.setattr(m, "plans", lambda *args: [None] * 24)
    monkeypatch.setattr(
        m,
        "inventories",
        lambda *args: (
            [],
            [dict(worker="failed")] if failure else [],
            {str(i): 15 for i in range(24)},
        ),
    )
    checkpoints = []
    monkeypatch.setattr(m, "run_checkpoint", lambda *args: checkpoints.append(args[-1]))
    if failure:
        with pytest.raises(ValueError, match="Terminal"):
            m.main(config)
        assert not checkpoints
    else:
        m.main(config)
        assert checkpoints == [10, 15]
    result = json.loads((tmp_path / "monitor_status.json").read_text())
    assert result["status"] == ("failed" if failure else "completed")


def test_monitor_deadline(tmp_path: Path, monkeypatch: pytest.MonkeyPatch) -> None:
    """A pilot that never appears cannot cause an infinite missing-file loop."""
    (tmp_path / "sources.json").write_text(json.dumps(dict(config={})))
    config = tmp_path / "config.json"
    config.write_text(
        json.dumps(
            dict(frozen=str(tmp_path), initial_registry="unused", deadline_hours=-1)
        )
    )
    monkeypatch.setattr(m, "WORK", tmp_path)
    monkeypatch.setattr(m, "journal", lambda *args: None)
    monkeypatch.setattr(m, "normalize_registry", lambda *args: {})
    with pytest.raises(TimeoutError):
        m.main(config)
