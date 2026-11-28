"""Independent native-confidence and geometry follow-through for matched cohorts."""

from __future__ import annotations

import hashlib
import importlib.util
import json
import logging
from pathlib import Path
import subprocess
import time
from typing import Any

from .ipsae2_sidecar import poll_cases
from .matched_comparison_plan import comparison_matrix


def write_ipsae2_overlay(source: Path, destination: Path) -> dict[str, str]:
    """Add an explicit native receipt list only to a distinct fresh source copy.

    Args:
        source: Canonical ipSAE2 preparation module.
        destination: Distinct snapshot file, absent or identical to source.

    Returns:
        Canonical and overlay SHA256 hashes.
    """
    original = source.read_bytes()
    if source.resolve() == destination.resolve() or (
        destination.exists() and source.samefile(destination)
    ):
        raise ValueError("Overlay must not alias canonical source")
    if destination.exists() and destination.read_bytes() != original:
        raise ValueError("Overlay destination changed")
    signature = "    root: Path,\n) -> Path:"
    selection = """    native_paths = sorted(
        (campaign / "prediction/cases").glob("*/native_prediction.json")
    )
    if len(native_paths) != 6:
        raise ValueError("Expected exactly six native prediction receipts")
"""
    replacement = """    if native_paths is None:
        native_paths = sorted(
            (campaign / "prediction/cases").glob("*/native_prediction.json")
        )
        if len(native_paths) != 6:
            raise ValueError("Expected exactly six native prediction receipts")
    elif not native_paths or len(set(native_paths)) != len(native_paths):
        raise ValueError("Explicit distinct completed native receipt paths required")
"""
    text = original.decode()
    if text.count(signature) != 1 or text.count(selection) != 1:
        raise ValueError("Unsupported canonical preparation source")
    patched = (
        text.replace(
            signature,
            "    root: Path,\n    native_paths: list[Path] | None = None,\n) -> Path:",
        )
        .replace(selection, replacement)
        .encode()
    )
    destination.write_bytes(patched)
    return {
        "canonical_sha256": hashlib.sha256(original).hexdigest(),
        "overlay_sha256": hashlib.sha256(patched).hexdigest(),
    }


def _write(path: Path, value: Any) -> None:
    with path.open("x") as stream:
        json.dump(value, stream, indent=2, allow_nan=False)
        stream.write("\n")


def _journal(config: dict[str, Any], phase: str, action: str) -> None:
    subprocess.run(
        [
            *config["journal_command"],
            "--phase",
            phase,
            "--action",
            action,
            "--permission-mode",
            "escalated",
            "--reason",
            "Independent matched native confidence and geometry reporting",
            "--rollback",
            "Preserve every failed and successful case artifact",
        ],
        check=True,
    )


def wait_for_controller(status: Path, interval: float = 30.0) -> int:
    """Wait for an explicit terminal job receipt, including nonzero exits.

    Args:
        status: Controller job status.json, initially absent or running.
        interval: Positive poll interval in seconds, at most 60.

    Returns:
        Recorded controller process exit status, irrespective of acceptance.
    """
    if not 0 < interval <= 60:
        raise ValueError("Controller poll interval must be within (0, 60]")
    while True:
        if status.exists():
            code = json.loads(status.read_text())["exit_status"]
            if code is not None:
                if type(code) is not int:
                    raise ValueError("Controller exit_status must be integer or null")
                return code
        logging.info("Waiting for terminal controller receipt: %s", status)
        time.sleep(interval)


def run_postprocess(config: dict[str, Any]) -> dict[str, Any]:
    """Score completed natives independently of Amber and retain every case.

    Args:
        config: Explicit campaign, prediction plan, output, snapshot preparation
            module and source pins, journal command, and preparation keyword paths.

    Returns:
        All-case confidence census plus geometry subprocess outcome.
    """
    if not config["input_sha256"]:
        raise ValueError("Explicit postworkflow source/input pins required")
    for path, expected in config["input_sha256"].items():
        if hashlib.sha256(Path(path).read_bytes()).hexdigest() != expected:
            raise ValueError(f"Postworkflow source/input changed: {path}")
    campaign, output = Path(config["campaign_root"]), Path(config["output"])
    plan = json.loads(Path(config["prediction_plan"]).read_text())
    names, seeds, _ = comparison_matrix(plan)
    # Controller exit status is deliberately irrelevant: its summary is terminal.
    controller = json.loads((campaign / "controller/summary.json").read_text())
    expected_cases = {f"{name}_seed_{seed}" for name in names for seed in seeds}
    if set(controller["cases"]) != expected_cases:
        raise ValueError("Terminal controller census differs from declared matrix")
    specification = importlib.util.spec_from_file_location(
        "nyl12_covalent._matched_ipsae2_prepare", config["preparation_module"]
    )
    if specification is None or specification.loader is None:
        raise ValueError("Explicit preparation overlay cannot load")
    module = importlib.util.module_from_spec(specification)
    specification.loader.exec_module(module)
    _journal(config, "intent", "Initialize independent post-controller workflow")
    output.mkdir(parents=True, exist_ok=False)
    cases = {}
    for case in sorted(expected_cases):
        native_path = campaign / "prediction/cases" / case / "native_prediction.json"
        _journal(config, "intent", f"Prepare and score native confidence: {case}")
        try:
            if controller["native_exit_status"][case] != 0:
                cases[case] = {
                    "status": "failed_native",
                    "mm_status": controller["cases"][case]["status"],
                }
            else:
                native = json.loads(native_path.read_text())
                if native["status"] != "native_prediction_completed":
                    raise ValueError("Native completion receipt required")
                prepared = module.prepare_completed_campaign(
                    campaign=campaign,
                    output=output / "ipsae2" / case,
                    native_paths=[native_path],
                    **{
                        key: Path(value) for key, value in config["preparation"].items()
                    },
                )
                sidecar = json.loads(prepared.read_text())
                scored = poll_cases(sidecar)
                cases[case] = scored["cases"][case]
        except (OSError, ValueError, KeyError, RuntimeError) as exc:
            cases[case] = {"status": "failed", "error": str(exc)}
        _write(output / f"confidence_{case}.json", cases[case])
        _journal(config, "outcome", f"Native confidence {case}: {cases[case]}")
    argv = config["geometry_command"] + [
        "--cohort-root",
        str(campaign),
        "--output",
        str(output / "geometry"),
    ]
    _journal(config, "intent", f"Combined four-site geometry: {json.dumps(argv)}")
    with (output / "geometry.log").open("x") as log:
        process = subprocess.run(
            argv, stdout=log, stderr=subprocess.STDOUT, check=False
        )
    report = {
        "cases": cases,
        "geometry": {"command": argv, "exit_status": process.returncode},
        "controller_cases": controller["cases"],
    }
    _write(output / "summary.json", report)
    _journal(
        config,
        "outcome",
        f"Postworkflow retained {len(cases)} native outcomes; geometry exit {process.returncode}",
    )
    return report
