"""Bounded six-case native Amber preparation and execution; no MD or retries."""

from __future__ import annotations

import argparse
import hashlib
import importlib.util
import json
import logging
from pathlib import Path
import shutil
import subprocess
import sys
from typing import Any

BASE = Path(__file__).resolve().parents[1]
CAMPAIGN = BASE.parent
ROOT = next(p for p in BASE.parents if (p / "pyproject.toml").is_file())
LOGGER = logging.getLogger(__name__)


def write(path: Path, value: Any) -> None:
    """Create a new strict JSON artifact."""
    with path.open("x") as stream:
        json.dump(value, stream, indent=2, allow_nan=False)
        stream.write("\n")


def digest(path: Path) -> str:
    """Return the SHA256 of an explicitly retained artifact."""
    return hashlib.sha256(path.read_bytes()).hexdigest()


def journal(phase: str, action: str, outcome: str) -> None:
    """Journal before and after every independently gated scientific batch."""
    subprocess.run(
        [
            sys.executable,
            str(ROOT / "scripts/record_agent_action.py"),
            "--log",
            str(ROOT / "output_agent_actions/20261021.jsonl"),
            "--agent",
            "six_design_amber_followthrough",
            "--phase",
            phase,
            "--action",
            action,
            "--permission-mode",
            "escalated",
            "--reason",
            outcome,
            "--rollback",
            "Retain all attempts and inputs",
        ],
        check=True,
    )


def source_guard() -> dict[str, Any]:
    """Reject changes to the exact six-case release, source or chemistry inputs."""
    release = json.loads((BASE / "release.json").read_text())
    if not release["Amber_authorized"] or release["MD_authorized"]:
        raise ValueError("Require explicit Amber-only release")
    if release["max_models"] != 6 or release["target_phi_sign"] != 1:
        raise ValueError("Require exact six models and positive target phi")
    for name, expected in release["input_sha256"].items():
        if digest(Path(name)) != expected:
            raise ValueError(f"Released input/source changed: {name}")
    return release


def prepare() -> None:
    """Canonicalize every accepted native case and validate its Amber topology."""
    from nyl12_covalent.matched_original_amber import _canonicalize, severe_clashes
    from nyl12_covalent.design_model_relaxation import relax_model

    release = source_guard()
    protocol = json.loads((BASE / "protocol.json").read_text())
    original = json.loads((CAMPAIGN / "config.json").read_text())
    primary = json.loads(
        Path(original["postprediction_references"]["primary_config"]).read_text()
    )
    candidates = {c["candidate"]: c for c in original["candidates"]}
    cases = []
    for row in sorted(
        original["cases"],
        key=lambda c: (c["candidate"] != "WT", c["seed"], c["candidate"]),
    ):
        name = row["identity"]
        journal(
            "intent",
            f"Prepare matched Amber {name}",
            "Explicit six-case Amber-only release",
        )
        assessment = json.loads(
            (CAMPAIGN / "execution_attempt02" / name / "assessment.json").read_text()
        )
        if assessment["physically_accepted"] is not True:
            raise ValueError(f"Unaccepted native case: {name}")
        old = json.loads(
            (
                CAMPAIGN / "execution_attempt02" / name / "native_prediction.json"
            ).read_text()
        )
        raw = Path(old["prediction_cif"])
        work = BASE / name
        work.mkdir()
        sequence = candidates[row["candidate"]]
        case = dict(
            case=name,
            candidate=row["candidate"],
            seed=row["seed"],
            case_input=str(work / "adapter_case.json"),
            native_receipt=str(work / "adapter_native.json"),
        )
        write(
            Path(case["case_input"]),
            {
                **case,
                "sequences": dict(
                    alpha=sequence["alpha_sequence"], beta=sequence["beta_sequence"]
                ),
            },
        )
        native = dict(
            case=name,
            candidate=row["candidate"],
            seed=row["seed"],
            status="native_prediction_completed",
            exit_status=old["exit_status"],
            target_phi_sign=1,
            prediction_cif=str(raw),
            prediction_cif_sha256=digest(raw),
            approved_reference_manifest=protocol["approved_reference_manifest"],
            ligand_graph_manifest=primary["ligand_graph_manifest"],
            input_sha256={str(Path(row["input"])): digest(Path(row["input"]))},
        )
        write(Path(case["native_receipt"]), native)
        stage = work / "amber"
        stage.mkdir()
        source = _canonicalize(
            case, {**protocol, "input_sha256": release["input_sha256"]}, stage
        )
        clash = severe_clashes(source)
        write(stage / "assembly_precheck.json", clash)
        if not clash["accepted"]:
            raise ValueError(f"Canonical assembly clashes: {name}")
        prepared = relax_model(
            source,
            stage / "relaxation",
            protocol["relaxation_config"],
            preparation_only=True,
        )
        for file in raw.parent.glob(f"*{raw.stem}*"):
            if file.is_file():
                (work / "native_confidence").mkdir(exist_ok=True)
                shutil.copy2(file, work / "native_confidence" / file.name)
        case.update(directory=str(work), native_accepted=True, preparation=prepared)
        cases.append(case)
        write(work / "case_ready.json", case)
        journal(
            "outcome",
            f"Prepare matched Amber {name}",
            json.dumps(
                dict(
                    charge=prepared["dry_topology"]["formal_solute_charge"],
                    salt=prepared["salt"],
                    accepted=True,
                )
            ),
        )
    write(BASE / "prepared_cases.json", dict(cases=cases, MD_authorized=False))


def run_case(name: str, gpu: str) -> None:
    """Minimize one exact prepared case, then measure geometry and chemistry."""
    from prepared_minimization import minimize_prepared
    from nyl12_covalent.design_case_postprocessing import process_design_case
    from nyl12_covalent.matched_original_amber import ENGINE, ENGINE_SHA256

    source_guard()
    if digest(ENGINE) != ENGINE_SHA256:
        raise ValueError("Violet Ada engine identity changed")
    ready = json.loads((BASE / name / "case_ready.json").read_text())
    if ready["case"] != name or ready["native_accepted"] is not True:
        raise ValueError("Prepared case identity/acceptance mismatch")
    work = BASE / name
    protocol = json.loads((BASE / "protocol.json").read_text())
    config = {**protocol["relaxation_config"], "gpu": gpu}
    clients = subprocess.run(
        ["nvidia-smi", "--query-compute-apps=gpu_uuid,pid", "--format=csv,noheader"],
        capture_output=True,
        text=True,
        check=True,
    )
    if any(line.split(",")[0].strip() == gpu for line in clients.stdout.splitlines()):
        raise RuntimeError("Assigned GPU has another compute client")
    journal(
        "intent",
        f"Minimize matched Amber {name}",
        f"GPU {gpu}; exact prepared inputs; no MD",
    )
    native = minimize_prepared(work / "amber/relaxation", config)
    base = work / "amber/relaxation"
    report = process_design_case(
        case=name,
        target_phi_sign=1,
        topology=base / "minimization/endpoint_complex.prmtop",
        before_restart=base / "system/dry.rst7",
        after_restart=base / "minimization/endpoint_complex.rst7",
        conversion=base / "system/conversion.json",
        output_dir=work / "postprocess",
        legacy_processor=Path(protocol["legacy_processor"]),
        whole_context_mapping=Path(config["mapping"]),
        source_mol2=Path(config["mol2"]),
    )
    gate = Path(json.loads((BASE / "release.json").read_text())["chemical_gate"])
    spec = importlib.util.spec_from_file_location("native_gate", gate)
    module = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(module)
    chemical = module.audit(base / "relaxed.pdb", work / "chemistry_after.json")
    record = dict(
        case=name,
        native_accepted=True,
        force_converged=native["force_converged"],
        chemical_after_accepted=chemical["accepted"],
        relaxation=native,
        postprocess=report,
        native_confidence=str(work / "native_confidence"),
        MD_launched=False,
    )
    write(work / "scientific_acceptance.json", record)
    journal(
        "outcome",
        f"Minimize matched Amber {name}",
        json.dumps(
            dict(
                force_converged=native["force_converged"],
                chemistry=chemical["accepted"],
            )
        ),
    )


def main() -> None:
    """Execute a preparation batch or one explicitly selected GPU case."""
    logging.basicConfig(level=logging.INFO)
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("stage", choices=("prepare", "run"))
    parser.add_argument("--case")
    parser.add_argument("--gpu")
    args = parser.parse_args()
    try:
        if args.stage == "prepare":
            prepare()
        else:
            if not args.case or not args.gpu:
                raise ValueError("Explicit case and physical GPU UUID required")
            run_case(args.case, args.gpu)
    except Exception as error:
        journal("outcome", f"Amber {args.stage} failed", repr(error))
        raise


if __name__ == "__main__":
    main()
