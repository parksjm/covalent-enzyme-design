"""Prepare, map and score one native Boltz result with the qualified ipSAE2 release."""

from __future__ import annotations

import argparse
import json
from pathlib import Path
import subprocess
import sys
from typing import Any

HERE = Path(__file__).resolve().parent
ROOT = next(p for p in HERE.parents if (p / "pyproject.toml").exists())
sys.path.insert(0, str(HERE / "source"))
from nyl12_covalent.ipsae2_scoring import (  # noqa: E402
    file_sha256,
    require_qualification,
    score_model_raw,
    verify_runtime,
)


def write(path: Path, value: Any) -> None:
    """Create an immutable JSON receipt."""
    with path.open("x") as stream:
        stream.write(
            json.dumps(value, indent=2, sort_keys=True, allow_nan=False) + "\n"
        )


def score_case(
    native_path: Path,
    assessment_path: Path,
    output: Path,
    runtime_path: Path,
    qualification_path: Path,
) -> dict[str, Any]:
    """Verify completed native QC, replay tokenizer mapping and score one model.

    Args:
        native_path: Successful native Boltz prediction receipt.
        assessment_path: Physical/chemical native assessment for the same case.
        output: New directory for scores.json and full TSV/process outputs.
        runtime_path: Qualified pinned ipSAE2 runtime definition.
        qualification_path: Accepted WT/design qualification for that runtime.

    Returns:
        Completed native scoring report; no relaxed coordinates are accepted.
    """
    runtime = json.loads(runtime_path.read_text())
    verify_runtime(runtime)
    require_qualification(json.loads(qualification_path.read_text()), runtime)
    native = json.loads(native_path.read_text())
    assessment = json.loads(assessment_path.read_text())
    if native["exit_status"] != 0 or assessment["physically_accepted"] is not True:
        raise ValueError("Successful native prediction and physical QC required")
    if (
        native["candidate"] != assessment["candidate"]
        or native["actual_seed"] != assessment["actual_seed"]
    ):
        raise ValueError("Native/assessment candidate or seed differs")
    case = native_path.parent.name
    prepared = output.parent / "prepared_cases" / case
    prepared.mkdir(parents=True, exist_ok=False)
    cif = Path(native["prediction_cif"])
    stem = cif.stem
    paths = {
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
        "original_native_receipt": {
            "path": str(native_path),
            "sha256": file_sha256(native_path),
        },
        "assessment": {
            "path": str(assessment_path),
            "sha256": file_sha256(assessment_path),
        },
        "artifacts": {
            k: {"path": str(p), "sha256": file_sha256(p)} for k, p in paths.items()
        },
    }
    write(prepared / "model_manifest.json", model)
    boltz_bin = Path(native["command"][0]).parent
    source_root = boltz_bin.parent / "lib/python3.12/site-packages/boltz"
    command = [
        str(boltz_bin / "python"),
        str(HERE / "source/verify_ipsae2_native_mapping.py"),
    ]
    for key, path in paths.items():
        command.extend([f"--{key}", str(path)])
    mapping_path = prepared / "native_mapping.json"
    command.extend(
        ["--boltz-source-root", str(source_root), "--output", str(mapping_path)]
    )
    with (prepared / "mapping.log").open("x") as log:
        process = subprocess.run(
            command, stdout=log, stderr=subprocess.STDOUT, check=False
        )
    write(
        prepared / "mapping_process.json",
        {"command": command, "returncode": process.returncode},
    )
    if process.returncode:
        raise RuntimeError(f"Native mapping failed; see {prepared}")
    mapping = json.loads(mapping_path.read_text())
    pairing = assessment["protein_pairing"]
    mapping.update(
        protomer_groups=pairing["protomer_groups"],
        physical_pairs_verified=pairing["physical_pairs_verified"],
    )
    write(prepared / "physical_pairing.json", pairing)
    return score_model_raw(model, mapping, runtime, output)


def main() -> None:
    """Run explicit per-case native-only scoring; caller supplies job/journal envelope."""
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--native-receipt", type=Path, required=True)
    parser.add_argument("--assessment", type=Path, required=True)
    parser.add_argument("--output", type=Path, required=True)
    parser.add_argument(
        "--runtime",
        type=Path,
        default=ROOT / "analysis/ipsae2_qualification_20261128/runtime.json",
    )
    parser.add_argument(
        "--qualification",
        type=Path,
        default=ROOT
        / "analysis/ipsae2_qualification_20261128/numerical_attempt01/qualification_acceptance.json",
    )
    args = parser.parse_args()
    score_case(
        args.native_receipt,
        args.assessment,
        args.output,
        args.runtime,
        args.qualification,
    )


if __name__ == "__main__":
    main()
