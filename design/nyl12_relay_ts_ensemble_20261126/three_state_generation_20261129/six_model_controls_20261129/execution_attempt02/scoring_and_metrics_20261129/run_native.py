"""Score exactly six QC-accepted native predictions with pinned ipSAE2."""

from __future__ import annotations

import json
import logging
from pathlib import Path
import subprocess
import sys
from typing import Any

OUT = Path(__file__).resolve().parent
ROOT = next(p for p in OUT.parents if (p / "pyproject.toml").exists())
RUN = OUT.parent
sys.path.insert(0, str(OUT / "source"))
from nyl12_covalent.ipsae2_scoring import (  # noqa: E402
    file_sha256,
    verify_runtime,
    require_qualification,
)
from nyl12_covalent.ipsae2_sidecar import poll_cases  # noqa: E402


def write(path: Path, value: Any) -> None:
    """Write a new authoritative JSON artifact without overwriting."""
    with path.open("x") as stream:
        json.dump(value, stream, indent=2, sort_keys=True, allow_nan=False)
        stream.write("\n")


def main() -> None:
    """Verify native identities and score six models in sequential CPU runs."""
    runtime_path = ROOT / "analysis/ipsae2_qualification_20261128/runtime.json"
    qualification = (
        ROOT
        / "analysis/ipsae2_qualification_20261128/numerical_attempt01/qualification_acceptance.json"
    )
    runtime = json.loads(runtime_path.read_text())
    verify_runtime(runtime)
    require_qualification(json.loads(qualification.read_text()), runtime)
    sources = json.loads((OUT / "source_manifest.json").read_text())
    for path, expected in sources.items():
        if file_sha256(path) != expected:
            raise ValueError(f"Frozen source mismatch: {path}")
    native_paths = sorted(RUN.glob("*/native_prediction.json"))
    if len(native_paths) != 6:
        raise ValueError("Exactly six native receipts required")
    cases = []
    for native_path in native_paths:
        native = json.loads(native_path.read_text())
        assessment_path = native_path.with_name("assessment.json")
        assessment = json.loads(assessment_path.read_text())
        if native["exit_status"] != 0 or not assessment["physically_accepted"]:
            raise ValueError(f"Native process/QC rejected {native_path}")
        case = native_path.parent.name
        case_out = OUT / "prepared_cases" / case
        case_out.mkdir(parents=True, exist_ok=False)
        cif = Path(native["prediction_cif"])
        stem = cif.stem
        artifacts = {
            "cif": cif,
            "pae": cif.with_name(f"pae_{stem}.npz"),
            "confidence": cif.with_name(f"confidence_{stem}.json"),
            "plddt": cif.with_name(f"plddt_{stem}.npz"),
            "structure": cif.parents[2] / "processed/structures" / f"{case}.npz",
        }
        model = {
            "case_id": case,
            "candidate": native["candidate"],
            "seed": native["actual_seed"],
            "artifacts": {
                k: {"path": str(v), "sha256": file_sha256(v)}
                for k, v in artifacts.items()
            },
        }
        normalized = {
            "status": "native_prediction_completed",
            "case": case,
            "candidate": native["candidate"],
            "seed": native["actual_seed"],
            "original_native_receipt": str(native_path),
            "original_native_receipt_sha256": file_sha256(native_path),
            "physical_assessment": str(assessment_path),
            "physical_assessment_sha256": file_sha256(assessment_path),
        }
        write(case_out / "normalized_native_receipt.json", normalized)
        write(case_out / "model_manifest.json", model)
        boltz = Path(native["command"][0]).parent
        source = boltz.parent / "lib/python3.12/site-packages/boltz"
        command = [
            str(boltz / "python"),
            str(OUT / "source/verify_ipsae2_native_mapping.py"),
        ]
        for key, path in artifacts.items():
            command.extend([f"--{key}", str(path)])
        command += [
            "--boltz-source-root",
            str(source),
            "--output",
            str(case_out / "native_mapping.json"),
        ]
        with (case_out / "mapping.log").open("x") as log:
            process = subprocess.run(
                command, stdout=log, stderr=subprocess.STDOUT, check=False
            )
        write(
            case_out / "mapping_process.json",
            {"command": command, "returncode": process.returncode},
        )
        if process.returncode:
            raise RuntimeError(f"Native mapping failed: {case}; see mapping.log")
        pairing = assessment["protein_pairing"]
        if pairing["physical_pairs_verified"] is not True:
            raise ValueError(f"Physical pairing unverified: {case}")
        write(case_out / "physical_pairing.json", pairing)
        cases.append(
            {
                "case_id": case,
                "native_receipt": str(case_out / "normalized_native_receipt.json"),
                "model_manifest": str(case_out / "model_manifest.json"),
                "mapping_receipt": str(case_out / "native_mapping.json"),
                "protomer_groups": pairing["protomer_groups"],
                "physical_pairs_verified": True,
                "physical_pairing_receipt": str(case_out / "physical_pairing.json"),
                "physical_pairing_sha256": file_sha256(
                    case_out / "physical_pairing.json"
                ),
            }
        )
    config = {
        "runtime": str(runtime_path),
        "qualification": str(qualification),
        "scoring_root": str(OUT / "native_ipsae2"),
        "cases": cases,
        "input_sha256": sources,
        "journal_command": [
            str(ROOT / ".venv/bin/python"),
            str(ROOT / "scripts/record_agent_action.py"),
            "--log",
            str(ROOT / "output_agent_actions/20261021.jsonl"),
            "--agent",
            "six_design_ipsae2_sidecar",
        ],
    }
    write(OUT / "sidecar_config.json", config)
    result = poll_cases(config)
    write(OUT / "native_status.json", result)
    if any(v["status"] != "completed" for v in result["cases"].values()):
        raise RuntimeError(
            "One or more native score cases failed; inspect native_status.json"
        )
    logging.info("Completed six native ipSAE2 cases")


if __name__ == "__main__":
    logging.basicConfig(level=logging.INFO)
    main()
