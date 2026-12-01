"""Check matched WT context survives collection of later new design cases."""

from __future__ import annotations

import json
from pathlib import Path
from typing import Any

import pytest

from nyl12_covalent.design_inspection_incremental import collect_ready


def test_completed_wt_reused_as_explicit_context(
    tmp_path: Path, monkeypatch: pytest.MonkeyPatch
) -> None:
    """A later design-only arrival still supplies qualified WT to native ranking."""
    root, release, source = (tmp_path / name for name in ("root", "release", "source"))
    for folder in (root, release, source):
        folder.mkdir()
    paths = {
        name: str(tmp_path / name)
        for name in ("amber_root", "native_root", "metrics_root")
    }
    spec = {**paths, "metrics_arguments": ["--parent-manifest", "explicit.json"]}
    (release / "builder_spec.json").write_text(json.dumps(spec))
    items = [
        {"case_id": "WT_seed1", "candidate": "WT"},
        {"case_id": "new_seed1", "candidate": "new"},
    ]
    (release / "cohort_metadata.json").write_text(json.dumps({"cases": items}))
    for item in items:
        name = item["case_id"]
        for key, relative, value in (
            (
                "amber_root",
                f"{name}/scientific_acceptance.json",
                {
                    k: True
                    for k in (
                        "native_accepted",
                        "force_converged",
                        "chemical_after_accepted",
                        "endpoint_assembly_accepted",
                    )
                },
            ),
            ("native_root", f"{name}/assessment.json", {}),
            ("metrics_root", f"native_ipsae2/{name}/scores.json", {}),
        ):
            path = Path(paths[key]) / relative
            path.parent.mkdir(parents=True, exist_ok=True)
            path.write_text(json.dumps(value))
    prior = root / "incremental/prior"
    prior.mkdir(parents=True)
    (prior / "complete.json").write_text(
        json.dumps({"cases": ["WT_seed1"], "entry": {"name": "prior"}})
    )
    calls: list[list[str]] = []

    def run(command: list[str], **kwargs: Any) -> None:
        calls.append(command)

    monkeypatch.setattr(
        "nyl12_covalent.design_inspection_incremental.subprocess.run", run
    )
    config = {
        "source_sha256": {},
        "source": str(source),
        "release": str(release),
        "score_python": "/qualified/python",
    }
    entries = collect_ready(config, root, "/qualified/python")
    assert len(calls) == 3 and len(entries) == 2
    batch = next(p for p in (root / "incremental").iterdir() if p.name != "prior")
    collected = json.loads((batch / "cohort_metadata.json").read_text())["cases"]
    assert [r["case_id"] for r in collected] == ["new_seed1", "WT_seed1"]
    assert calls[0][-1] == "2"
    repeated = collect_ready(config, root, "/qualified/python")
    assert {entry["name"] for entry in repeated} == {entry["name"] for entry in entries}
    assert len(calls) == 3
