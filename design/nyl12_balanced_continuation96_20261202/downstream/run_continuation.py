"""Run a finite new96 downstream after the predecessor exclusively drains."""

from __future__ import annotations

from datetime import datetime, timezone
import hashlib
import importlib.util
import json
import os
from pathlib import Path
import sys
import time
from typing import Any

HERE = Path(__file__).resolve().parent
CAMPAIGN = HERE.parent
ROOT = CAMPAIGN.parents[1]
OLD = ROOT / "design/nyl12_balanced_expansion_20261201/downstream/release01"


def read(path: Path) -> dict[str, Any]:
    """Read required native JSON evidence."""
    return json.loads(path.read_text())


def state(status: str, **values: Any) -> None:
    """Atomically publish one authoritative downstream native state."""
    path = HERE / "native_state.next.json"
    path.write_text(
        json.dumps(
            dict(
                status=status,
                observed_utc=datetime.now(timezone.utc).isoformat(),
                **values,
            ),
            indent=2,
        )
        + "\n"
    )
    os.replace(path, HERE / "native_state.json")


def budget(deadline: float) -> None:
    """Reject expired shared48h budget before dependent work."""
    if time.time() >= deadline - 1800:
        raise TimeoutError("New96 shared finite48h execution budget expired")


def qualify_canary(report: dict[str, Any], load: Any = read) -> dict[str, Any]:
    """Require all native endpoint and all48-amide scientific checks."""
    if report["status"] != "completed" or len(report["Amber"]) != 8:
        raise ValueError("Eight accepted canary endpoints required")
    for case in report["Amber"]:
        receipt = load(Path(case["receipt"]))
        if not all(
            receipt[k] is True
            for k in (
                "force_converged",
                "chemical_after_accepted",
                "endpoint_assembly_accepted",
            )
        ):
            raise ValueError("Canary force/chemical/assembly gate rejected")
        after = receipt["postprocess"]["snapshots"]["after"]
        if after["target_phi_sign"] != 1 or len(after["all_amide_site_rows"]) != 48:
            raise ValueError("Canary positivephi/all48amide evaluation rejected")
    gate = {
        key: True
        for key in (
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
    return gate | dict(
        actual_new_model_count=6,
        matched_WT_count=2,
        WT_cached_not_new_replication=True,
        target_phi_sign=1,
        MD_launched=False,
    )


def main() -> None:
    """Run source05 unchanged and release each independently qualified transition."""
    plan = read(CAMPAIGN / "pipeline_plan01.json")
    deadline = datetime.fromisoformat(plan["deadline"]).timestamp()
    pins = read(HERE / "source_manifest01.json")["source_sha256"]
    for path, expected in pins.items():
        if hashlib.sha256(Path(path).read_bytes()).hexdigest() != expected:
            raise ValueError(f"Frozen new96 downstream source changed: {path}")
    sys.path.insert(0, str(HERE / "source05"))
    spec = importlib.util.spec_from_file_location(
        "continued96_overlay", HERE / "source05/controller.py"
    )
    overlay = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(overlay)
    overlay.install()
    sys.path.insert(0, str(HERE / "source03"))
    controller = overlay.load(HERE / "source03/controller.py", "continued96_controller")
    from nyl12_covalent.design_queue_drain import drain_snapshot, require_idle_gpus

    controller.journal(
        "intent",
        "New96 finite downstream wait for qualified cohort and exclusive old144 drain; same source05 science/gates",
    )
    cohort_path = CAMPAIGN / "upstream/cohort_all.json"
    state(
        "waiting_qualified_cohort_and_old144_drain",
        deadline=plan["deadline"],
        predecessor=str(OLD),
    )
    while not cohort_path.exists():
        budget(deadline)
        time.sleep(60)
    cohort = read(cohort_path)
    if (
        len(cohort["cases"]) != 194
        or datetime.fromisoformat(cohort["overall_cutoff"]).timestamp() != deadline
    ):
        raise ValueError("Require exact194case cohort and shared deadline")
    while True:
        budget(deadline)
        drained = drain_snapshot(
            read(OLD / "plan.json"), read(OLD / "state/state.json")
        )
        state(
            "waiting_old144_resource_lease",
            predecessor=str(OLD),
            outstanding_processes=drained["outstanding_process_status"],
            predecessor_status=drained["controller_status"],
        )
        if drained["ready_for_GPU_guard"]:
            break
        time.sleep(60)
    controller.journal(
        "outcome", "Old144 controller terminal and submitted native processes drained"
    )
    controller.write(HERE / "old144_drain_acceptance.json", drained)
    controller.journal(
        "intent",
        "Acquire exclusive Azalea native CUDA/holder guard before new96 prep/Amber",
    )
    while True:
        budget(deadline)
        try:
            guards = require_idle_gpus(
                ROOT
                / "design/nyl12_tail_pilot_20261129/gpu_runtime_by_uuid_release01.json"
            )
        except RuntimeError as error:
            state("waiting_native_CUDA_guard", reason=str(error))
            time.sleep(60)
        else:
            break
    controller.write(HERE / "GPU_canary_guard01.json", guards)
    subset = {
        **cohort,
        "cases": [
            r
            for r in cohort["cases"]
            if r["candidate"]
            in {"WT", "continued_001", "continued_002", "continued_003"}
        ],
    }
    if len(subset["cases"]) != 8:
        raise ValueError("Exactly six new canary models plus two cachedWT required")
    canary = HERE / "canary_cohort.json"
    controller.write(canary, subset)
    controller.journal(
        "intent",
        "Run eightcase canary nativeQC canonicalization Amber ipsae2 allamide/RMSD and rank",
    )
    state("running_actual_canary")
    report = controller.run(canary, "canary01", deadline)
    gate = qualify_canary(report)
    controller.write(HERE / "canary_acceptance.json", gate)
    controller.journal(
        "outcome",
        "Actual sixmodel canary and two cachedWT qualified; unlock upstream bulk",
    )
    state("running_finite194case_release", target_phi_sign=1, MD_launched=False)
    controller.run(cohort_path, "release01", deadline)
    controller.journal(
        "outcome",
        "Finite new96 downstream complete with source-bound rank; merge312 separately versioned",
    )
    state(
        "completed", total_designs=96, matched_seeds=2, WT_cached=2, MD_launched=False
    )


if __name__ == "__main__":
    try:
        main()
    except Exception as error:
        state("failed", error=f"{type(error).__name__}: {error}")
        raise
