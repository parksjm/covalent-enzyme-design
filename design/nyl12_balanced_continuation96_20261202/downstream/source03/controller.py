"""Run the fixed balanced144 cohort through an actual six-model canary."""

from __future__ import annotations

import hashlib
import json
import os
from pathlib import Path
import subprocess
import sys
import time
from typing import Any

HERE = Path(__file__).resolve().parent
OUT = HERE.parent
CAMPAIGN = OUT.parent
ROOT = CAMPAIGN.parents[1]
PYTHON = str(ROOT / ".venv/bin/python")
sys.path.insert(0, str(HERE / "runtime/src"))
from nyl12_covalent.design_pipeline import watch  # noqa: E402
from nyl12_covalent.design_queue_drain import require_idle_gpus  # noqa: E402
from publish import publish as rank, publish_combined  # noqa: E402


def read(path: Path) -> Any:
    """Read an explicitly selected evidence file."""
    return json.loads(path.read_text())


def write(path: Path, value: Any) -> None:
    """Publish a new immutable receipt."""
    with path.open("x") as handle:
        json.dump(value, handle, indent=2, allow_nan=False)
        handle.write("\n")


def journal(phase: str, action: str) -> None:
    """Record each bounded transition before dependent mutations."""
    subprocess.run(
        [
            PYTHON,
            str(ROOT / "scripts/record_agent_action.py"),
            "--log",
            str(ROOT / "output_agent_actions/20261021.jsonl"),
            "--agent",
            "continued96_downstream",
            "--phase",
            phase,
            "--action",
            action,
            "--permission-mode",
            "escalated",
            "--reason",
            "Authorized finite continuation96 end-to-end cohort",
            "--rollback",
            "Preserve evidence; no unrelated process signals",
        ],
        check=True,
    )


def execute(
    argv: list[str], log: Path, deadline: float, *, score: bool = False
) -> None:
    """Run one fixed command with retained output and the shared deadline."""
    remaining = int(deadline - time.time())
    if remaining <= 0:
        raise TimeoutError("Shared nonrenewable72h deadline reached")
    env = dict(os.environ)
    env.update(OMP_NUM_THREADS="1", OPENBLAS_NUM_THREADS="1", MKL_NUM_THREADS="1")
    if score:
        env["PYTHONPATH"] = str(HERE / "frozen_source")
        env["CUDA_VISIBLE_DEVICES"] = ""
    write(
        log.with_suffix(".command.json"), {"command": argv, "deadline_unix": deadline}
    )
    with log.open("x") as handle:
        result = subprocess.run(
            ["/usr/bin/timeout", "--kill-after=30s", f"{remaining}s", *argv],
            cwd=ROOT,
            env=env,
            stdout=handle,
            stderr=subprocess.STDOUT,
            check=False,
        )
    write(log.with_suffix(".process.json"), {"exit_status": result.returncode})
    result.check_returncode()


def run(cohort_path: Path, label: str, deadline: float) -> dict[str, Any]:
    """Run a finite manifest and collect the same native confidence contract."""
    output = OUT / label
    if not (output / "plan.json").exists():
        execute(
            [
                PYTHON,
                str(HERE / "prepare.py"),
                "--output",
                str(output),
                "--cohort",
                str(cohort_path),
            ],
            OUT / f"{label}_prepare.log",
            deadline,
        )
    journal("outcome", f"Prepared immutable {label} native/Amber/scoring plan")
    journal("intent", f"Run {label} plan with strict force/chemistry/assembly gates")
    state = watch(output / "plan.json", output / "state", 60)
    report = output / "metrics/final_full_metrics.json"
    if not report.exists():
        raise RuntimeError(f"No final numerical metrics after {state['status']}")
    journal("outcome", f"Finite {label} controller status={state['status']}")
    journal(
        "intent",
        f"Score latest source native contact-chain unions and six alpha pairs; rank {label}",
    )
    execute(
        [
            str(ROOT / "environments/ipsae2_20261128/.venv/bin/python"),
            str(HERE / "run_cohort.py"),
            "--metrics",
            str(report),
            "--output",
            str(output / "metrics/contact_union"),
        ],
        OUT / f"{label}_contact_union.log",
        deadline,
        score=True,
    )
    result = rank(output, read(cohort_path))
    journal(
        "outcome",
        f"Published {label} source-bound union/alpha/all-amide/RMSD Pareto contract; ranked={len(result['ranked'])}",
    )
    return read(report)


def main() -> None:
    """Hold full native release until all six real model endpoints pass."""
    manifest = read(OUT / "launch_manifest03.json")
    deadline = manifest["overall_deadline_unix"]
    journal(
        "intent",
        "Verify frozen balanced144 downstream sources; wait finite cohort manifest",
    )
    for path, expected in manifest["source_sha256"].items():
        if hashlib.sha256(Path(path).read_bytes()).hexdigest() != expected:
            raise ValueError(f"Changed frozen source: {path}")
    cohort_path = CAMPAIGN / "upstream/cohort_all.json"
    while not cohort_path.exists():
        if time.time() >= deadline - 1800:
            raise TimeoutError("No generated finite cohort before shared deadline")
        time.sleep(60)
    cohort = read(cohort_path)
    from datetime import datetime

    if datetime.fromisoformat(cohort["overall_cutoff"]).timestamp() != deadline:
        raise ValueError("Upstream/downstream shared deadline mismatch")
    if len(cohort["cases"]) != 290:
        raise ValueError("Require144designs×2seeds plus2matched WT")
    candidates = {"WT", "balanced_001", "balanced_002", "balanced_003"}
    subset = {
        **cohort,
        "cases": [r for r in cohort["cases"] if r["candidate"] in candidates],
    }
    if len(subset["cases"]) != 8:
        raise ValueError("Six actual design models plus matched WT required")
    canary_cohort = OUT / "canary_cohort.json"
    if read(canary_cohort) != subset:
        raise ValueError("Existing canary identities differ")
    journal(
        "outcome", "Finite290 manifest accepted; six balanced canary identities frozen"
    )
    journal("intent", "Verify Azalea native CUDA/holder guards then run actual canary8")
    while time.time() < deadline - 1800:
        try:
            guards = require_idle_gpus(
                ROOT
                / "design/nyl12_tail_pilot_20261129/gpu_runtime_by_uuid_release01.json"
            )
        except RuntimeError as exc:
            journal("outcome", f"Azalea resource guard busy; no signals: {exc}")
            time.sleep(60)
            journal("intent", "Retry native GPU guard inside unchanged finite deadline")
        else:
            break
    else:
        raise TimeoutError("No accepted Azalea GPU allocation before shared deadline")
    write(OUT / "GPU_canary_guard03.json", guards)
    report = run(canary_cohort, "canary03", deadline)
    if report["status"] != "completed" or len(report["Amber"]) != 8:
        raise ValueError("Actual complete six-design-model canary rejected")
    for case in report["Amber"]:
        receipt = read(Path(case["receipt"]))
        if not all(
            receipt[k] is True
            for k in (
                "force_converged",
                "chemical_after_accepted",
                "endpoint_assembly_accepted",
            )
        ):
            raise ValueError("Canary independent scientific acceptance failed")
        after = receipt["postprocess"]["snapshots"]["after"]
        if after["target_phi_sign"] != 1 or len(after["all_amide_site_rows"]) != 48:
            raise ValueError("Canary must retain unchanged +phi/all48 evaluation")
    gate = {
        k: True
        for k in (
            "accepted",
            "process_completed",
            "Amber_force_converged",
            "chemical_after_accepted",
            "endpoint_assembly_accepted",
            "native_ipsae2_completed",
            "positive_phi_comparison_completed",
            "ranking_completed",
        )
    }
    gate.update(
        actual_new_model_count=6,
        matched_WT_count=2,
        target_phi_sign=1,
        MD_launched=False,
    )
    write(OUT / "canary_acceptance.json", gate)
    journal(
        "intent",
        "Canary accepted; automatically execute all290 declared cases; preserve failures",
    )
    run(cohort_path, "release01", deadline)
    journal(
        "intent",
        "Join source-bound tail48 and balanced144 selection contracts; WT once",
    )
    combined = publish_combined(OUT / "release01", Path(manifest["baseline_directory"]))
    journal(
        "outcome",
        f"Combined selection complete; ranked={len(combined['ranked'])}; nomination remains PI decision",
    )


if __name__ == "__main__":
    main()
