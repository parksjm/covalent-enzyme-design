"""Freeze the existing source and matched chemistry inputs for downstream release."""

from __future__ import annotations

import json
from pathlib import Path
import shutil
from typing import Any

from nyl12_covalent.design_pipeline_manifest import read_json


def freeze_inputs(
    root: Path,
    output: Path,
    upstream: dict[str, Any],
    remote: dict[str, Any],
    remote_path: Path,
    guards_path: Path,
    source_directory: Path,
) -> tuple[Path, dict[str, Any], list[Path], Path, Path, dict[str, Any]]:
    """Copy a qualified source closure and recover explicit existing chemistry inputs.

    Args:
        root: Project root containing existing qualified source and parameter releases.
        output: New downstream release directory.
        upstream: Authorized finite upstream cohort manifest.
        remote: Explicit qualified prepared-minimizer transport options.
        remote_path: Immutable transport-options file.
        guards_path: Immutable per-GPU native CUDA qualification specs.
        source_directory: Metrics callbacks to preserve in the release.

    Returns:
        Source root, matched protocol, pinned external files, graph, native QC
        script and per-candidate genotype/lineage records.
    """
    frozen = output / "source"
    shutil.copytree(
        root / "src/nyl12_covalent",
        frozen / "src/nyl12_covalent",
        ignore=shutil.ignore_patterns("__pycache__", "*.pyc"),
    )
    for name in (
        "run_design_pipeline.py",
        "run_design_pipeline_case.py",
        "analyze_design_structure_comparison.py",
    ):
        target = frozen / "scripts" / name
        target.parent.mkdir(parents=True, exist_ok=True)
        shutil.copy2(root / "scripts" / name, target)
    shutil.copytree(
        source_directory,
        frozen / "metrics",
        ignore=shutil.ignore_patterns("__pycache__", "*.pyc"),
    )
    old = (
        root
        / "design/nyl12_relay_ts_ensemble_20261126/three_state_generation_20261129/six_model_controls_20261129/amber_followthrough_20261129_attempt01"
    )
    protocol = read_json(old / "protocol.json")
    external = [
        Path(protocol[key])
        for key in (
            "approved_reference_manifest",
            "canonical_adapter",
            "legacy_processor",
        )
    ]
    relaxation = protocol["relaxation_config"]
    external += [
        Path(relaxation[key]) for key in ("mol2", "mapping", "engine", "tleap")
    ]
    external += [p for p in Path(relaxation["release"]).rglob("*") if p.is_file()]
    wt_plan = read_json(Path(upstream["cases"][0]["plan"]))
    graph = Path(wt_plan["assessment_config"]["ligand_graph_manifest"])
    chemical = Path(wt_plan["assessment_config"]["chemical_gate"])
    external.extend(
        (graph, chemical, remote_path, guards_path, Path(remote["prepared_adapter"]))
    )
    native_pool = json.loads(Path(upstream["source_pool"]).read_text())
    records = {row["candidate_id"]: row for row in native_pool}
    records["WT"] = dict(
        candidate_id="WT",
        alpha_sequence=wt_plan["sequences"]["alpha"],
        beta_sequence=wt_plan["sequences"]["beta"],
        mutation_count=0,
        source_parent=None,
        profile_ids=[],
        source_parents=[],
        strata=[],
    )
    return frozen, protocol, external, graph, chemical, records
