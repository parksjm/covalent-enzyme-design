"""Continue unchanged source03 scheduling with sweep-scoped input verification."""

import importlib.util
import hashlib
from pathlib import Path
import sys
import time
from typing import Any

from sweep_cache import verification_sweep
from sweep_journal import SweepJournal, launch_with_journal

HERE = Path(__file__).resolve().parent
ORIGINAL = HERE.parent / "source03"


def load(path: Path, name: str) -> Any:
    """Load an explicitly selected preserved source module.

    Args:
        path: Existing immutable Python source.
        name: Explicit module identity.

    Returns:
        Loaded module.
    """
    spec = importlib.util.spec_from_file_location(name, path)
    if spec is None or spec.loader is None:
        raise RuntimeError(f"Cannot load required source: {path}")
    module = importlib.util.module_from_spec(spec)
    sys.modules[name] = module
    spec.loader.exec_module(module)
    return module


def install(*, launch_override: Any = None) -> Any:
    """Install only the input-verification overlay and return the pipeline."""
    sys.path.insert(0, str(ORIGINAL / "runtime/src"))
    import nyl12_covalent  # noqa: F401

    load(
        HERE / "design_pipeline_manifest.py", "nyl12_covalent.design_pipeline_manifest"
    )
    from nyl12_covalent import design_pipeline

    original_run = design_pipeline.run_once
    original_journal = design_pipeline._journal
    original_launch = (
        design_pipeline._launch if launch_override is None else launch_override
    )

    def run_once(plan_path: Path, output: Path) -> dict[str, Any]:
        import json

        pins = json.loads((HERE / "manifest.json").read_text())["source_sha256"]
        for raw, expected in pins.items():
            if hashlib.sha256(Path(raw).read_bytes()).hexdigest() != expected:
                raise ValueError(f"Changed source05 orchestration source: {raw}")
        plan = design_pipeline.read_json(plan_path)
        trace = HERE.parent / "sweep_traces05" / f"sweep_{time.time_ns()}.jsonl"
        with verification_sweep(), SweepJournal(plan, trace, original_journal) as batch:
            design_pipeline._journal = batch.record

            def launch(stage: dict[str, Any], work: Path) -> dict[str, Any]:
                return launch_with_journal(
                    plan, stage, work, original_launch, original_journal
                )

            design_pipeline._launch = launch
            try:
                return original_run(plan_path, output)
            finally:
                design_pipeline._journal = original_journal
                design_pipeline._launch = original_launch

    design_pipeline.run_once = run_once
    return design_pipeline


def main() -> None:
    """Resume the original controller with unchanged plans and deadlines."""
    install()
    sys.path.insert(0, str(ORIGINAL))
    controller = load(ORIGINAL / "controller.py", "balanced_source03_controller")
    manifest = controller.read(HERE.parent / "launch_manifest03.json")
    for raw, expected in manifest["source_sha256"].items():
        if hashlib.sha256(Path(raw).read_bytes()).hexdigest() != expected:
            raise ValueError(f"Changed frozen source: {raw}")
    gate = controller.read(HERE.parent / "canary_acceptance.json")
    if gate["accepted"] is not True:
        raise ValueError("Existing real canary acceptance is required")
    cohort = ORIGINAL.parent.parent / "upstream/cohort_all.json"
    controller.run(cohort, "release01", manifest["overall_deadline_unix"])
    controller.publish_combined(
        HERE.parent / "release01", Path(manifest["baseline_directory"])
    )


if __name__ == "__main__":
    main()
