"""Test the analysis-only one-manifest orchestration boundary."""

from __future__ import annotations

import json
from pathlib import Path

import pytest

from nyl12_covalent import design_md_comparison_run as runner

from test_design_md_comparison import manifest as comparison_manifest


@pytest.fixture()
def manifest(tmp_path: Path) -> dict:
    """Reuse the isolated matched input fixture."""
    return comparison_manifest.__wrapped__(tmp_path)


def test_one_manifest_run(
    tmp_path: Path, monkeypatch: pytest.MonkeyPatch, manifest: dict
) -> None:
    """Orchestration preserves exact producer artifacts and matched comparison."""
    sources = {r["name"]: r for r in manifest["replicas"]}

    def produce(config: dict, output: Path) -> None:
        output.mkdir()
        source = sources[config["fixture_name"]]
        receipt = json.loads(Path(source["qualification"]["path"]).read_text())
        (output / "qualification.json").write_text(json.dumps(receipt))

    monkeypatch.setattr(runner, "produce", produce)
    config = {
        "comparison": {k: v for k, v in manifest.items() if k != "replicas"},
        "replicas": [
            {
                "name": r["name"],
                "cohort": r["cohort"],
                "producer": {"seed": r["seed"], "fixture_name": r["name"]},
            }
            for r in manifest["replicas"]
        ],
    }
    output = tmp_path / "run"
    result = runner.run_manifest(config, output)
    assert result["cohorts"]["WT"]["independent_replicas"] == 2
    assert (output / "comparison_manifest.json").is_file()
    assert (output / "comparison.json").is_file()
    config["replicas"][0]["name"] = "../unsafe"
    with pytest.raises(ValueError, match="Safe replica"):
        runner.run_manifest(config, tmp_path / "bad")
