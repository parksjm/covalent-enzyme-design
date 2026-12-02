"""Exercise real prospective manifest preparation without scientific dispatch."""

from datetime import datetime, timedelta, timezone
import importlib.util
import json
from pathlib import Path
import sys

import pytest

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
import prepare_upstream as preparation  # noqa: E402


def test_actual_preparation_limits_server_and_keeps_two_gpus(tmp_path: Path) -> None:
    """Native source and manifests enforce one MSA producer and two predictors."""
    old = HERE.parents[1] / "nyl12_balanced_expansion_20261201"
    pool = json.loads((old / "generation/deduplicated_pool.json").read_text())[:96]
    generation = tmp_path / "generation"
    generation.mkdir()
    (generation / "scientific_acceptance.json").write_text(
        json.dumps({"accepted": True, "unique_count": 96})
    )
    (generation / "deduplicated_pool.json").write_text(json.dumps(pool))
    (tmp_path / "pipeline_plan01.json").write_text(
        json.dumps({"deadline": "2026-12-04T23:00:00+00:00"})
    )
    module_spec = importlib.util.spec_from_file_location(
        "independent_preparation", HERE / "prepare_upstream.py"
    )
    assert module_spec is not None and module_spec.loader is not None
    module = importlib.util.module_from_spec(module_spec)
    module_spec.loader.exec_module(module)
    module.CAMPAIGN = tmp_path
    module.UP = tmp_path / "upstream"
    module.main()
    cohort = json.loads((module.UP / "cohort_all.json").read_text())
    assert len(cohort["candidates"]) == 96
    assert len(cohort["cases"]) == cohort["max_models"] == 194
    assert cohort["msa_concurrency"] == 1
    runtime = module.UP / "preparation_source/release02"
    rolling = (runtime / "rolling_upstream.py").read_text()
    assert "msa = ThreadPoolExecutor(max_workers=1)" in rolling
    assert "predictions = ThreadPoolExecutor(max_workers=2)" in rolling
    assert "for i in range(1)]" in (runtime / "prepare_candidate.py").read_text()
    assert len(json.loads((module.UP / "wave02.json").read_text())["candidates"]) == 48
    assert not (module.UP / "wave03.json").exists()
    for path, digest in cohort["source_sha256"].items():
        assert preparation.digest(Path(path)) == digest


def test_elapsed_budget_fails() -> None:
    """The fixed continuation cannot silently renew its deadline."""
    from run_campaign import require_budget

    with pytest.raises(TimeoutError):
        require_budget(
            {"deadline": (datetime.now(timezone.utc) - timedelta(seconds=1)).isoformat()}
        )
