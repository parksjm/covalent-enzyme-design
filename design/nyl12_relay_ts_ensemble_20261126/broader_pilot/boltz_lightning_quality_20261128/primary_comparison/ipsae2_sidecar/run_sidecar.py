"""Score completed primary cases with the existing qualified native ipSAE2 tool."""

from __future__ import annotations

import argparse
import json
import logging
import os
from pathlib import Path
import subprocess
import time
from typing import Any

from contracts import case_identity, model_manifest, pairing_groups
from nyl12_covalent.ipsae2_scoring import (
    file_sha256,
    require_qualification,
    score_model_raw,
    verify_runtime,
)

LOGGER = logging.getLogger(__name__)
SEEDS = (2026112801, 2026112802)
CANDIDATES = ("WT", "relay_prot101_03", "relay_prot101_07")
ARMS = ("upstream_server", "lightning_local")


def read(path: Path) -> dict[str, Any]:
    """Read one explicit JSON contract."""
    return json.loads(path.read_text())


def write(path: Path, value: dict[str, Any]) -> None:
    """Publish a new immutable JSON record without replacing prior evidence."""
    path.parent.mkdir(parents=True, exist_ok=True)
    with path.open("x") as handle:
        handle.write(json.dumps(value, indent=2, allow_nan=False) + "\n")


def journal(root: Path, phase: str, action: str) -> None:
    """Require an append-only action journal event before dependent mutations."""
    subprocess.run(
        [
            str(root / ".venv/bin/python"),
            str(root / "scripts/record_agent_action.py"),
            "--log",
            str(root / "output_agent_actions/20261021.jsonl"),
            "--agent",
            "primary_ipsae2_sidecar",
            "--phase",
            phase,
            "--action",
            action,
            "--permission-mode",
            "escalated",
            "--reason",
            "PI-approved supplementary native ipSAE2 comparison",
            "--rollback",
            "Preserve native files and scores; stop only sidecar",
        ],
        check=True,
        capture_output=True,
        text=True,
    )


def score_case(
    case: Path, output: Path, root: Path, runtime: dict[str, Any]
) -> dict[str, Any]:
    """Map and score a physically accepted case while preserving failed evidence.

    Args:
        case: Existing independent prediction case directory.
        output: New sidecar output directory for this case.
        root: Repository root with qualified mapping verifier.
        runtime: Already verified and technically qualified ipSAE2 runtime.

    Returns:
        Explicit scoring status and original native confidence evidence paths.
    """
    receipt_path = case / "native_prediction.json"
    assessment_path = case / "assessment.json"
    if not receipt_path.exists() or not assessment_path.exists():
        return {
            "status": "not_scored_missing_prediction_or_assessment",
            "case_failure": str(case / "case_failure.json"),
            "native_confidence": str(case / "confidence_native.json"),
        }
    native, assessment = read(receipt_path), read(assessment_path)
    identity = case_identity(native)
    if assessment["physically_accepted"] is not True:
        return {
            "status": "not_scored_physical_rejection",
            "case_id": identity,
            "assessment": str(assessment_path),
            "assessment_sha256": file_sha256(assessment_path),
            "native_receipt": str(receipt_path),
            "native_receipt_sha256": file_sha256(receipt_path),
            "interpretation": "Raw native confidence remains in primary evidence; no score imputation",
        }
    model = model_manifest(native, receipt_path)
    pairing = assessment["protein_pairing"]
    groups = pairing_groups(pairing)
    predictor = native["runtime"]
    for path, expected in predictor["input_sha256"].items():
        if file_sha256(path) != expected:
            raise ValueError(f"Predictor source changed: {path}")
    output.mkdir(parents=True, exist_ok=False)
    write(output / "model_manifest.json", model)
    write(output / "physical_pairing.json", pairing)
    command = [
        predictor["python"],
        str(root / "scripts/verify_ipsae2_native_mapping.py"),
    ]
    for key, artifact in model["artifacts"].items():
        command.extend([f"--{key}", artifact["path"]])
    mapping_path = output / "native_mapping.json"
    command.extend(
        [
            "--boltz-source-root",
            predictor["source_root"],
            "--output",
            str(mapping_path),
        ]
    )
    with (output / "mapping.log").open("x") as handle:
        process = subprocess.run(
            command, stdout=handle, stderr=subprocess.STDOUT, check=False
        )
    write(
        output / "mapping_process.json",
        {"command": command, "returncode": process.returncode},
    )
    if process.returncode:
        raise RuntimeError(f"Native mapping verification failed: {identity}")
    mapping = read(mapping_path)
    if mapping["artifacts"] != model["artifacts"]:
        raise ValueError("Native mapping receipt does not match artifact hashes")
    mapping.update(protomer_groups=groups, physical_pairs_verified=True)
    scores = score_model_raw(model, mapping, runtime, output / "scoring")
    return {
        "status": scores["status"],
        "case_id": identity,
        "candidate": native["candidate"],
        "actual_seed": native["actual_seed"],
        "arm": native["arm"],
        "scores": str(output / "scoring/scores.json"),
        "assessment": str(assessment_path),
        "assessment_sha256": file_sha256(assessment_path),
        "native_chain_pairing": pairing["physical_pairs"],
    }


def run(config_path: Path, *, watch: bool) -> dict[str, Any]:
    """Wait for terminal primary workers and score the twelve explicit cases.

    Args:
        config_path: Sidecar configuration pinning qualified runtime and sources.
        watch: Whether to await primary terminal-worker contracts.

    Returns:
        Terminal sidecar summary or explicit pending state.
    """
    config = read(config_path)
    root, primary, output = (Path(config[key]) for key in ("root", "primary", "output"))
    for path, expected in config["input_sha256"].items():
        if file_sha256(path) != expected:
            raise ValueError(f"Sidecar source pin changed: {path}")
    runtime = read(Path(config["runtime"]))
    verify_runtime(runtime)
    require_qualification(read(Path(config["qualification"])), runtime)
    workers = [primary / "workers" / f"seed_{seed}.json" for seed in SEEDS]
    deadline = time.monotonic() + 48 * 3600
    while not all(p.exists() and read(p)["status"] == "terminal" for p in workers):
        if not watch:
            return {"status": "pending_primary_workers"}
        if time.monotonic() >= deadline:
            raise TimeoutError(
                "Primary workers did not reach terminal status within48hours"
            )
        time.sleep(60)
    summary: dict[str, Any] = {
        "status": "completed",
        "cases": {},
        "primary_worker_sha256": {str(p): file_sha256(p) for p in workers},
        "interpretation": "Supplementary native confidence; no PA6 pLDDT/ipSAE2 gate or activity ranking",
    }
    for candidate in CANDIDATES:
        for seed in SEEDS:
            for arm in ARMS:
                identity = f"{candidate}_seed_{seed}_{arm}"
                result_path = output / "case_results" / f"{identity}.json"
                if result_path.exists():
                    summary["cases"][identity] = read(result_path)
                    continue
                journal(root, "intent", f"Qualify native mapping and score {identity}")
                try:
                    result = score_case(
                        primary / "cases" / candidate / f"actual_seed_{seed}" / arm,
                        output / "prepared_cases" / identity,
                        root,
                        runtime,
                    )
                except (OSError, KeyError, ValueError, RuntimeError) as exc:
                    LOGGER.exception("ipSAE2 case failed: %s", identity)
                    result = {"status": "failed", "error": str(exc)}
                write(result_path, result)
                summary["cases"][identity] = result
                journal(root, "outcome", f"ipSAE2 {identity}: {result['status']}")
    journal(root, "intent", "Publish twelve-case ipSAE2 summary")
    write(output / "summary.json", summary)
    journal(root, "outcome", "Twelve-case ipSAE2 summary retained; primary untouched")
    return summary


def main() -> None:
    """Execute a CPU-only supplementary sidecar with bounded numeric threads."""
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--config", required=True, type=Path)
    parser.add_argument("--watch", action="store_true")
    args = parser.parse_args()
    if os.environ.get("CUDA_VISIBLE_DEVICES") != "":
        raise ValueError(
            "Explicit CUDA_VISIBLE_DEVICES='' required for CPU-only sidecar"
        )
    logging.basicConfig(level=logging.INFO)
    LOGGER.info(
        "ipSAE2 sidecar status: %s", run(args.config, watch=args.watch)["status"]
    )


if __name__ == "__main__":
    main()
