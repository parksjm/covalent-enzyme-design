"""Explicit failed-source reporting and immutable continuation adoption contracts."""

from __future__ import annotations

import json
from pathlib import Path
import pytest

from export_native import export
from nyl12_covalent.neb_umbrella_campaign import digest


def binding(tmp_path: Path) -> dict:
    """Create one pending, explicitly pinned source descriptor."""
    p = tmp_path / "old/prepared.json"
    p.parent.mkdir()
    p.write_text(json.dumps(dict(windows=[dict(label="old", bias={}, stages=[])])))
    return dict(
        jobs=[
            dict(
                label="old",
                prepared=str(p),
                prepared_sha256=digest(p),
                state_id="logical/old",
                new_history=False,
                lineage={},
                group="original_twelve",
            )
        ],
        native_roots=[str(tmp_path / "old")],
        adoptions=str(tmp_path / "adoptions.jsonl"),
        adoption_root=str(tmp_path / "adopted"),
    )


def test_failed_source_explicit_healthy_collection_not_aborted(tmp_path: Path) -> None:
    """A failed native worker is preserved as evidence while an empty prefix waits."""
    b = binding(tmp_path)
    (Path(b["jobs"][0]["prepared"]).parent / "window_status.json").write_text(
        json.dumps(dict(status="failed", error="metadata root"))
    )
    result = export(b, {}, tmp_path / "cache")
    assert result["jobs"][0]["blocks"] == []
    assert result["failed"][0]["kind"] == "native_failed"
    assert result["native_engines"] == []


def test_source_prepared_change_rejected(tmp_path: Path) -> None:
    """A path matching the old name is insufficient when its exact input changed."""
    b = binding(tmp_path)
    Path(b["jobs"][0]["prepared"]).write_text("{}")
    with pytest.raises(ValueError, match="prepared changed"):
        export(b, {}, tmp_path / "cache")


def test_exact_exited_worker_adoption(tmp_path: Path) -> None:
    """A verified adoption replaces the source descriptor while retaining its ID."""
    b = binding(tmp_path)
    old = b["jobs"][0]
    p = tmp_path / "adopted/case/prepared.json"
    p.parent.mkdir(parents=True)
    p.write_text(json.dumps(dict(windows=[dict(label="old", bias={}, stages=[])])))
    manifest = p.parent / "manifest.json"
    manifest.write_text("{}")
    record = dict(
        label="old",
        prepared=str(p),
        prepared_sha256=digest(p),
        parent_prepared=old["prepared"],
        parent_prepared_sha256=old["prepared_sha256"],
        logical_state_id="logical/old",
        prefix_replacement=True,
        original_worker_exited=True,
        native_first5ps_not_rerun=True,
        discard_once_ps=5,
        manifest=str(manifest),
        manifest_sha256=digest(manifest),
    )
    Path(b["adoptions"]).write_text(json.dumps(record) + "\n")
    result = export(b, {}, tmp_path / "cache")
    assert result["jobs"][0]["state_id"] == "logical/old"
    assert result["jobs"][0]["prepared"] == str(p)
    record["original_worker_exited"] = False
    Path(b["adoptions"]).write_text(json.dumps(record) + "\n")
    with pytest.raises(ValueError, match="adoption contract"):
        export(b, {}, tmp_path / "cache2")
    record["original_worker_exited"] = True
    Path(b["adoptions"]).write_text(
        json.dumps(record) + "\n" + json.dumps(record) + "\n"
    )
    with pytest.raises(ValueError, match="Duplicate adoption"):
        export(b, {}, tmp_path / "cache3")
