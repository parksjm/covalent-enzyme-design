"""Source-pinned per-case Amber stages for an explicitly released native cohort."""

from __future__ import annotations

import argparse
import hashlib
import importlib.util
import json
from pathlib import Path
import subprocess
import socket
from typing import Any


def _write(path: Path, data: Any) -> None:
    with path.open("x") as stream:
        json.dump(data, stream, indent=2, allow_nan=False)
        stream.write("\n")


def validate_config(config: dict[str, Any]) -> None:
    """Require authorized chemistry, immutable source closure and actual native QC.

    Args:
        config: Explicit case, protocol, work, native_qc and qualified source pins.

    Raises:
        ValueError: Authorization, native QC, source origin or hashes differ.
    """
    if config["Amber_authorized"] is not True or config["MD_authorized"] is not False:
        raise ValueError("Require explicit Amber-only authorization")
    if config["protocol"]["target_phi_sign"] != 1:
        raise ValueError("Require explicit positive target phi")
    case = config["case"]
    if Path(case["case"]).name != case["case"] or case["case"] in (".", ".."):
        raise ValueError("Unsafe case identity")
    import nyl12_covalent

    qualified = Path(config["qualified_source_root"]).resolve()
    if Path(nyl12_covalent.__file__).resolve().parent != qualified:
        raise ValueError("Package origin differs from qualified frozen source closure")
    if not config["source_sha256"]:
        raise ValueError("Explicit immutable source/input hashes required")
    for name, expected in config["source_sha256"].items():
        source = Path(name)
        if (
            not source.is_absolute()
            or hashlib.sha256(source.read_bytes()).hexdigest() != expected
        ):
            raise ValueError(f"Frozen source/input changed: {name}")
    required = [
        *qualified.glob("*.py"),
        Path(config["qualified_minimizer"]),
        Path(config["chemical_gate"]),
        Path(config["native_qc"]),
        Path(case["native_receipt"]),
        Path(case["case_input"]),
    ]
    required += [Path(name) for name in config["protocol"]["input_sha256"]]
    protocol = config["protocol"]
    required += [
        Path(protocol[key])
        for key in (
            "approved_reference_manifest",
            "canonical_adapter",
            "legacy_processor",
        )
    ]
    required += [
        Path(protocol["relaxation_config"][key])
        for key in ("mol2", "mapping", "engine", "tleap")
    ]
    required += [
        path
        for path in Path(protocol["relaxation_config"]["release"]).rglob("*")
        if path.is_file()
    ]
    if any(str(path.resolve()) not in config["source_sha256"] for path in required):
        raise ValueError("Qualified closure or required case input lacks a hash pin")
    qc = json.loads(Path(config["native_qc"]).read_text())
    if qc["physically_accepted"] is not True:
        raise ValueError("Native physical acceptance required")
    native = json.loads(Path(case["native_receipt"]).read_text())
    if (
        qc["candidate"] != case["candidate"]
        or qc["actual_seed"] != case["seed"]
        or native["candidate"] != case["candidate"]
        or native["seed"] != case["seed"]
        or native["case"] != case["case"]
    ):
        raise ValueError("Native receipt/QC identity differs from configured case")
    if not Path(config["work"]).is_absolute():
        raise ValueError("Absolute isolated work directory required")
    if "gpu_runtime" in config:
        required_pins = config["gpu_runtime"]["input_sha256"]
        if not required_pins or any(
            config["source_sha256"].get(path) != sha
            for path, sha in required_pins.items()
        ):
            raise ValueError("GPU runtime probe closure lacks qualified source pins")


def prepare_case(config: dict[str, Any]) -> dict[str, Any]:
    """Canonicalize and validate one accepted native case without running Amber.

    Args:
        config: Validated explicit source-pinned per-case stage configuration.

    Returns:
        Preparation receipt, topology audits and canonical coordinate location.
    """
    validate_config(config)
    from nyl12_covalent.design_model_relaxation import relax_model
    from nyl12_covalent.matched_original_amber import _canonicalize, severe_clashes

    work = Path(config["work"])
    work.mkdir(parents=True, exist_ok=False)
    amber = work / "amber"
    amber.mkdir()
    source = _canonicalize(config["case"], config["protocol"], amber)
    clash = severe_clashes(source)
    _write(amber / "assembly_precheck.json", clash)
    if not clash["accepted"]:
        raise ValueError("Canonical assembly has severe interchain clashes")
    prepared = relax_model(
        source,
        amber / "relaxation",
        config["protocol"]["relaxation_config"],
        preparation_only=True,
    )
    receipt = dict(
        case=config["case"]["case"],
        native_accepted=True,
        canonical=str(source),
        preparation=prepared,
    )
    _write(work / "case_ready.json", receipt)
    return receipt


def run_case(config: dict[str, Any], gpu: str) -> dict[str, Any]:
    """Run one prepared minimization and separate force and chemical acceptance.

    Args:
        config: Same immutable configuration used for preparation.
        gpu: Explicit physical GPU UUID reserved by the enclosing controller.

    Returns:
        Native process, force and chemical results and all-amide postprocessing.
    """
    validate_config(config)
    from nyl12_covalent.design_case_postprocessing import process_design_case
    from nyl12_covalent.matched_original_amber import (
        ENGINE,
        ENGINE_SHA256,
        severe_clashes,
    )

    if not gpu.startswith("GPU-"):
        raise ValueError("Explicit physical GPU UUID required")
    engine = Path(config["protocol"]["relaxation_config"]["engine"])
    if "engine_qualification" in config:
        qualification = config["engine_qualification"]
        if (
            qualification["accepted"] is not True
            or qualification["hostname"] != socket.gethostname()
        ):
            raise ValueError("Explicit accepted host engine qualification required")
        if (
            str(engine) != qualification["engine"]
            or hashlib.sha256(engine.read_bytes()).hexdigest()
            != qualification["engine_sha256"]
        ):
            raise ValueError("Qualified host engine changed")
    elif (
        engine != ENGINE
        or hashlib.sha256(ENGINE.read_bytes()).hexdigest() != ENGINE_SHA256
    ):
        raise ValueError("Qualified Violet Ada engine changed")
    if "gpu_runtime" in config:
        from nyl12_covalent.design_gpu_guard import require_idle

        resource = require_idle(config["gpu_runtime"], gpu)
        _write(Path(config["work"]) / "gpu_resource_gate.json", resource)
    else:
        clients = subprocess.run(
            [
                "nvidia-smi",
                "--query-compute-apps=gpu_uuid,pid",
                "--format=csv,noheader",
            ],
            capture_output=True,
            text=True,
            check=True,
        )
        if any(row.split(",")[0].strip() == gpu for row in clients.stdout.splitlines()):
            raise RuntimeError("Assigned GPU has another compute client")
    work = Path(config["work"])
    ready = json.loads((work / "case_ready.json").read_text())
    if ready["case"] != config["case"]["case"] or ready["native_accepted"] is not True:
        raise ValueError("Prepared case identity/acceptance mismatch")
    spec = importlib.util.spec_from_file_location(
        "qualified_minimizer", config["qualified_minimizer"]
    )
    module = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(module)
    protocol = config["protocol"]
    relaxation = {**protocol["relaxation_config"], "gpu": gpu}
    minimizer_options = config.get("minimizer_options", {})
    if set(minimizer_options) & relaxation.keys():
        raise ValueError(
            "Minimizer transport options cannot replace scientific configuration"
        )
    relaxation.update(minimizer_options)
    base = work / "amber/relaxation"
    native = module.minimize_prepared(base, relaxation)
    report = process_design_case(
        case=ready["case"],
        target_phi_sign=1,
        topology=base / "minimization/endpoint_complex.prmtop",
        before_restart=base / "system/dry.rst7",
        after_restart=base / "minimization/endpoint_complex.rst7",
        conversion=base / "system/conversion.json",
        output_dir=work / "postprocess",
        legacy_processor=Path(protocol["legacy_processor"]),
        whole_context_mapping=Path(relaxation["mapping"]),
        source_mol2=Path(relaxation["mol2"]),
    )
    spec = importlib.util.spec_from_file_location(
        "qualified_native_gate", config["chemical_gate"]
    )
    module = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(module)
    chemistry = module.audit(base / "relaxed.pdb", work / "chemistry_after.json")
    assembly = severe_clashes(base / "relaxed.pdb")
    _write(work / "endpoint_assembly_QC.json", assembly)
    receipt = dict(
        case=ready["case"],
        native_accepted=True,
        force_converged=native["force_converged"],
        chemical_after_accepted=chemistry["accepted"],
        endpoint_assembly_accepted=assembly["accepted"],
        endpoint_assembly_QC=assembly,
        relaxation=native,
        postprocess=report,
        MD_launched=False,
    )
    _write(work / "scientific_acceptance.json", receipt)
    return receipt


def main() -> None:
    """Run an explicit bounded stage; the pipeline owns journaling and tmux."""
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("stage", choices=("prepare", "run"))
    parser.add_argument("--config", type=Path, required=True)
    parser.add_argument("--gpu")
    args = parser.parse_args()
    config = json.loads(args.config.read_text())
    if args.stage == "prepare":
        prepare_case(config)
    elif args.gpu:
        run_case(config, args.gpu)
    else:
        raise ValueError("run requires an explicit GPU UUID")


if __name__ == "__main__":
    main()
