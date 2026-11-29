"""Source-pinned WT structural and Amber followthrough; no prediction launches."""

from __future__ import annotations

import argparse
from datetime import datetime, timezone
import hashlib
import json
import os
from pathlib import Path
import subprocess
import sys
import time
from typing import Any


def digest(path: Path) -> str:
    """Hash a retained source or input artifact."""
    value = hashlib.sha256()
    with path.open("rb") as handle:
        for block in iter(lambda: handle.read(1024 * 1024), b""):
            value.update(block)
    return value.hexdigest()


def write(path: Path, record: Any) -> None:
    """Write strict JSON acceptance evidence."""
    path.write_text(json.dumps(record, indent=2, allow_nan=False) + "\n")


def validate_release(config: dict[str, Any]) -> None:
    """Reject changed source, chemistry, seed, host or processing allocation."""
    if config["target_phi_sign"] != 1 or config["candidates"] != [
        "relay_prot101_03",
        "relay_prot101_07",
    ]:
        raise ValueError("This release authorizes WT followthrough only")
    if config["seeds"] != [2026112801, 2026112802]:
        raise ValueError("No seed expansion allowed")
    if not config["input_sha256"]:
        raise ValueError("Explicit immutable source/input pins required")
    for name, expected in config["input_sha256"].items():
        if digest(Path(name)) != expected:
            raise ValueError(f"Released source/input changed: {name}")


def decision(rows: list[dict[str, Any]]) -> dict[str, Any]:
    """Keep physical validity separate from the positive-site progression gate."""
    if len(rows) != 2 or {r["seed"] for r in rows} != {2026112801, 2026112802}:
        raise ValueError("Require exactly the two prescribed WT controls")
    physical = all(
        r["native_accepted"] and r["force_converged"] and r["chemical_after_accepted"]
        for r in rows
    )
    positive = any(r["positive_ab_after"] >= 1 for r in rows)
    return {
        "both_wt_physically_accepted": physical,
        "one_wt_positive_ab_retained": positive,
        "matched_design_followup_scientifically_eligible": physical and positive,
        "design_followup_launched": False,
        "release_requirement": "Separate immutable design runner release required",
        "interpretation": "Bounded method qualification; no activity improvement claim",
    }


def journal(config: dict[str, Any], phase: str, action: str, result: str) -> None:
    """Append an action before and after dependent computations."""
    subprocess.run(
        [
            sys.executable,
            str(Path(config["root"]) / "scripts/record_agent_action.py"),
            "--log",
            str(Path(config["root"]) / "output_agent_actions/20261021.jsonl"),
            "--agent",
            "steering_followthrough",
            "--phase",
            phase,
            "--action",
            action,
            "--permission-mode",
            "escalated",
            "--reason",
            result,
            "--rollback",
            "Preserve all outputs and immutable source snapshots",
        ],
        check=True,
    )


def chemical_gate(
    config: dict[str, Any], source: Path, destination: Path
) -> dict[str, Any]:
    """Run strict covalent and stereochemistry acceptance in the declared runtime."""
    argv = [
        config["chemistry_python"],
        config["chemistry_gate_script"],
        "--input",
        str(source),
        "--output",
        str(destination),
    ]
    with destination.with_suffix(".log").open("x") as log:
        process = subprocess.run(
            argv,
            env={
                **os.environ,
                "CUDA_VISIBLE_DEVICES": "",
                "OMP_NUM_THREADS": "1",
                "OPENBLAS_NUM_THREADS": "1",
                "MKL_NUM_THREADS": "1",
            },
            stdout=log,
            stderr=subprocess.STDOUT,
            check=False,
        )
    record = json.loads(destination.read_text())
    if (
        process.returncode not in (0, 2)
        or (process.returncode == 0) != record["accepted"]
    ):
        raise RuntimeError("Chemical gate process/receipt mismatch")
    return record


def process_case(config: dict[str, Any], seed: int, gpu: str) -> dict[str, Any]:
    """Screen one native assembly, score confidence, then run matched Amber."""
    from nyl12_covalent.ipsae2_sidecar import poll_cases
    from nyl12_covalent.matched_original_amber import run_case
    import importlib.util

    validate_release(config)
    candidate = config["active_candidate"]
    work = Path(config["case_work"][candidate][str(seed)])
    native_path = work / "native_prediction.json"
    deadline = time.monotonic() + 24 * 3600
    while time.monotonic() < deadline:
        native = json.loads(native_path.read_text())
        if native["status"] == "native_prediction_completed":
            break
        if native["status"] == "failed":
            raise RuntimeError(
                "Native process failed; no followthrough or seed expansion"
            )
        time.sleep(30)
    else:
        raise TimeoutError("Native prediction did not complete within24hours")
    if native["status"] != "native_prediction_completed" or native["exit_status"]:
        raise ValueError("Native prediction must have completed successfully")
    if digest(Path(native["prediction_cif"])) != native["prediction_cif_sha256"]:
        raise ValueError("Native coordinates changed")
    name = native["case"]
    out = Path(config["output"]) / f"{candidate}_seed_{seed}"
    out.mkdir(parents=True, exist_ok=False)
    case_input = json.loads((work / "control_plan.json").read_text())["case"]
    case_input.update(
        input=native["command"][2],
        remote_input=native["command"][2],
        remote_output=native["command"][native["command"].index("--out_dir") + 1],
    )
    write(out / "case.json", case_input)
    gate_output = out / "native_gate"
    gate_argv = [
        config["boltz_python"],
        config["native_gate_script"],
        str(native["prediction_cif"]),
        str(out / "case.json"),
        native["ligand_graph_manifest"],
        str(gate_output),
    ]
    with (out / "native_gate.log").open("x") as log:
        gate_process = subprocess.run(
            gate_argv,
            env={
                **os.environ,
                "CUDA_VISIBLE_DEVICES": "",
                "OMP_NUM_THREADS": "1",
                "OPENBLAS_NUM_THREADS": "1",
                "MKL_NUM_THREADS": "1",
            },
            stdout=log,
            stderr=subprocess.STDOUT,
            check=False,
        )
    graph = json.loads((gate_output / "native_gate.json").read_text())
    if gate_process.returncode and graph["accepted"]:
        raise RuntimeError("Native gate process failed despite accepted receipt")
    row = {
        "candidate": candidate,
        "seed": seed,
        "native_accepted": graph["accepted"],
        "force_converged": False,
        "positive_ab_after": 0,
        "native_gate": graph,
        "chemical_after_accepted": False,
        "native_cif": native["prediction_cif"],
        "native_cif_sha256": native["prediction_cif_sha256"],
        "steered_receipt_sha256": digest(native_path),
        "control_plan_sha256": digest(work / "control_plan.json"),
    }
    write(out / "progression.json", row)
    if not graph["accepted"]:
        return row
    chemistry_before = chemical_gate(
        config, Path(native["prediction_cif"]), out / "chemistry_before.json"
    )
    row["chemistry_before"] = chemistry_before
    if not chemistry_before["accepted"]:
        row["native_accepted"] = False
        row["status"] = "rejected_native_chemistry_no_Amber"
        write(out / "progression.json", row)
        return row
    spec = importlib.util.spec_from_file_location(
        "nyl12_covalent._steering_ipsae_prepare", config["ipsae_overlay"]
    )
    if spec is None or spec.loader is None:
        raise ImportError(config["ipsae_overlay"])
    module = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(module)
    prepared = module.prepare_completed_campaign(
        campaign=Path(config["root"]),
        output=out / "ipsae2",
        native_paths=[native_path],
        **{key: Path(value) for key, value in config["ipsae_preparation"].items()},
    )
    confidence = poll_cases(json.loads(prepared.read_text()))
    write(out / "confidence.json", confidence)
    plan = json.loads(Path(config["amber_template"]).read_text())
    plan["relaxation_config"]["gpu"] = gpu
    case = {
        "candidate": candidate,
        "seed": seed,
        "case": name,
        "case_input": str(out / "case.json"),
        "native_receipt": str(native_path),
    }
    # run_case is the qualified per-case primitive; six-case validate_plan is not
    # called because this explicit release contains exactly two WT controls.
    result = run_case(case, plan, out / "amber")
    write(out / "amber_result.json", result)
    if result["status"] == "completed":
        after_pdb = (
            Path(result["postprocess"])
            / "canonical_before_after"
            / f"{name}_after"
            / "canonical_mature_local.pdb"
        )
        chemistry_after = chemical_gate(config, after_pdb, out / "chemistry_after.json")
        row["chemistry_after"] = chemistry_after
        row["chemical_after_accepted"] = chemistry_after["accepted"]
    row.update(
        force_converged=result.get("force_converged", False),
        positive_ab_after=result.get("positive_ab_after", 0),
        amber=result,
    )
    write(out / "progression.json", row)
    return row


def main() -> None:
    """Execute only one reviewed WT processing case on a reserved GPU."""
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("config", type=Path)
    parser.add_argument(
        "--seed", type=int, required=True, choices=(2026112801, 2026112802)
    )
    parser.add_argument("--gpu", required=True, choices=("0", "1"))
    args = parser.parse_args()
    config = json.loads(args.config.read_text())
    os.environ["NYL12_PROJECT_ROOT"] = config["root"]
    journal(config, "intent", f"WT followthrough {args.seed}", "Lead-reviewed phase2")
    try:
        result = process_case(config, args.seed, args.gpu)
    except (ValueError, KeyError, OSError, RuntimeError) as exc:
        journal(config, "outcome", f"WT followthrough {args.seed} failed", str(exc))
        failure = Path(config["output"]) / f"worker_{args.seed}_failed.json"
        failure.parent.mkdir(parents=True, exist_ok=True)
        write(failure, {"error_type": type(exc).__name__, "error": str(exc)})
        raise
    journal(config, "outcome", f"WT followthrough {args.seed}", json.dumps(result))
    write(
        Path(config["output"]) / f"worker_{args.seed}.json",
        {"ended_utc": datetime.now(timezone.utc).isoformat(), "result": result},
    )


if __name__ == "__main__":
    main()
