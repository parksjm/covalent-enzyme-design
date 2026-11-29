"""Bounded isolated upstream execution; native QC controls progression, Amber held."""

from __future__ import annotations

import argparse
import importlib.util
import json
import logging
import os
from pathlib import Path
import subprocess
import sys
import time
from typing import Any

sys.path.insert(0, str(Path(__file__).resolve().parents[2] / "source"))

from campaign_common import digest, journal, verify  # noqa: E402
from input_adapter import BASE, native_command, validate  # noqa: E402

LOGGER = logging.getLogger(__name__)
RUN = Path(__file__).resolve().parents[1]


def write(path: Path, data: Any) -> None:
    """Create one immutable process/scientific receipt."""
    with path.open("x") as stream:
        json.dump(data, stream, indent=2, allow_nan=False)
        stream.write("\n")


def bounded(
    argv: list[str], log: Path, seconds: int, environment: dict[str, str]
) -> None:
    """Run one process tree under GNU timeout, preserving exact command/log."""
    if seconds <= 0:
        raise TimeoutError("Global campaign time budget exhausted")
    command = ["/usr/bin/timeout", "--kill-after=30s", f"{seconds}s", *argv]
    write(log.with_suffix(".command.json"), dict(argv=command, environment=environment))
    config = json.loads((BASE / "config.json").read_text())
    journal(config, "intent", log.stem, json.dumps(command))
    with log.open("x") as stream:
        result = subprocess.run(
            command,
            env={**os.environ, **environment},
            stdout=stream,
            stderr=subprocess.STDOUT,
            check=False,
        )
    write(log.with_suffix(".process.json"), dict(exit_status=result.returncode))
    journal(config, "outcome", log.stem, f"exit={result.returncode}")
    result.check_returncode()


def identity_guard(
    config: dict[str, Any], receipt: dict[str, Any], provider: dict[str, Any]
) -> None:
    """Require the declared canonical sequence map before any native QC."""
    names = {row["candidate"]: row for row in config["candidates"]}
    candidate = names[receipt["candidate"]]
    expected = dict(alpha=candidate["alpha_sequence"], beta=candidate["beta_sequence"])
    if provider["sequences"][receipt["candidate"]] != expected:
        raise ValueError("Native provider/canonical candidate sequence mismatch")
    if receipt["actual_seed"] not in config["seeds"]:
        raise ValueError("Undeclared native seed")


def qc(
    config: dict[str, Any],
    receipt: dict[str, Any],
    provider: dict[str, Any],
    work: Path,
) -> dict[str, Any]:
    """Apply unchanged qualified native assessment after the canonical identity guard."""
    from assess_case import assess

    identity_guard(config, receipt, provider)
    baseline = json.loads(
        Path(config["postprediction_references"]["primary_config"]).read_text()
    )
    return assess(baseline, receipt, provider, work)


def resource_gate(deadline: float) -> None:
    """Wait finitely for two idle GPU0/two-logical-CPU samples."""
    spec = importlib.util.spec_from_file_location(
        "resources", BASE.parent / "attempt02/resource_queue.py"
    )
    gate = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(gate)
    consecutive = 0
    while time.monotonic() < deadline:
        sample = gate.resources()
        consecutive = consecutive + 1 if gate.resource_ready(**sample) else 0
        LOGGER.info("GPU0/CPU resource release consecutive%d/2", consecutive)
        if consecutive == 2:
            return
        time.sleep(60)
    raise TimeoutError("Finite resource wait exhausted")


def run() -> None:
    """Execute at most six cases; first WT must pass QC; no retries or Amber dispatch."""
    config = json.loads((BASE / "config.json").read_text())
    release = json.loads((RUN / "release.json").read_text())
    if release["approved_for_launch"] is not True or release["max_models"] != 6:
        raise ValueError("Explicit six-case execution release required")
    verify(release["source_sha256"])
    validate(config)
    deadline = time.monotonic() + 24 * 3600
    resources_until = min(deadline, time.monotonic() + 12 * 3600)
    environment = dict(
        CUDA_VISIBLE_DEVICES="GPU-ec7e1af2-0974-2893-d34b-411eee82bbd6",
        OMP_NUM_THREADS="2",
        OPENBLAS_NUM_THREADS="2",
        MKL_NUM_THREADS="2",
        NUMEXPR_NUM_THREADS="2",
        PYTHONDONTWRITEBYTECODE="1",
    )
    request = json.loads(Path(config["server_request"]).read_text())
    provider_path = Path(request["output_directory"]) / "ready.json"
    if not provider_path.exists():
        if Path(request["output_directory"]).exists():
            raise FileExistsError(
                "Incomplete MSA attempt requires review; no server resend"
            )
        bounded(
            [
                config["native_runtime"]["python"],
                str(BASE / "source/prepare_native_msas.py"),
                "--request",
                config["server_request"],
            ],
            RUN / "fresh_MSA.log",
            3600,
            environment,
        )
    validate(config, check_msa=True)
    provider = json.loads(provider_path.read_text())
    ordered = sorted(
        config["cases"],
        key=lambda case: (case["candidate"] != "WT", case["seed"], case["candidate"]),
    )
    outcomes = []
    for case in ordered:
        if len(outcomes) >= 6:
            raise ValueError("Six-model budget exceeded")
        verify(release["source_sha256"])
        resource_gate(min(deadline, resources_until))
        work = RUN / case["identity"]
        work.mkdir()
        argv = native_command(config, case)
        receipt = dict(
            candidate=case["candidate"],
            actual_seed=case["seed"],
            arm="upstream_server",
            command=argv,
            exit_status=0,
            input_yaml_sha256=digest(Path(case["input"])),
        )
        bounded(
            argv,
            work / "prediction.log",
            min(10800, int(deadline - time.monotonic())),
            environment,
        )
        name = Path(case["input"]).stem
        folder = Path(case["output"]) / f"boltz_results_{name}" / "predictions" / name
        receipt["prediction_cif"] = str(folder / f"{name}_model_0.cif")
        write(work / "native_prediction.json", receipt)
        identity_guard(config, receipt, provider)
        bounded(
            [
                str(Path(config["root"]) / ".venv/bin/python"),
                str(Path(__file__)),
                "--qc-receipt",
                str(work / "native_prediction.json"),
                "--provider",
                str(provider_path),
                "--work",
                str(work),
            ],
            work / "native_QC.log",
            min(1800, int(deadline - time.monotonic())),
            {**environment, "CUDA_VISIBLE_DEVICES": ""},
        )
        assessment = json.loads((work / "assessment.json").read_text())
        outcomes.append(
            dict(
                case=case["identity"],
                physically_accepted=assessment["physically_accepted"],
            )
        )
        write(
            RUN / f"checkpoint_{len(outcomes)}.json",
            dict(outcomes=outcomes, Amber_launched=False),
        )
        if len(outcomes) == 1 and assessment["physically_accepted"] is not True:
            raise RuntimeError("Fresh first WT native QC failed; remaining five held")
    write(
        RUN / "terminal.json",
        dict(accepted=True, outcomes=outcomes, models=6, Amber_launched=False),
    )


def main() -> None:
    """Dispatch the finite released campaign or one existing-output native assessment."""
    logging.basicConfig(level=logging.INFO)
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--qc-receipt", type=Path)
    parser.add_argument("--provider", type=Path)
    parser.add_argument("--work", type=Path)
    args = parser.parse_args()
    if args.qc_receipt is not None:
        config = json.loads((BASE / "config.json").read_text())
        qc(
            config,
            json.loads(args.qc_receipt.read_text()),
            json.loads(args.provider.read_text()),
            args.work,
        )
        return
    try:
        run()
    except Exception as error:
        write(
            RUN / "failure.json",
            dict(accepted=False, error=repr(error), Amber_launched=False),
        )
        raise


if __name__ == "__main__":
    main()
