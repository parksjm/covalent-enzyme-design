"""Run a fixed48h continuation campaign with an actual complete canary gate."""

from __future__ import annotations

from datetime import datetime, timezone
import json
import os
from pathlib import Path
import shutil
import subprocess
import sys
import time
from typing import Any

CAMPAIGN = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(CAMPAIGN / "source01"))
sys.path.insert(0, str(CAMPAIGN / "source01"))
from generate_continuation import journal  # noqa: E402

FIELDS = (
    "process_completed",
    "Amber_force_converged",
    "chemical_after_accepted",
    "endpoint_assembly_accepted",
    "native_ipsae2_completed",
    "positive_phi_comparison_completed",
    "ranking_completed",
)


def state(status: str, **values: Any) -> None:
    """Atomically publish the authoritative numerical orchestration state."""
    path = CAMPAIGN / "state.next.json"
    path.write_text(
        json.dumps(
            {
                "status": status,
                "observed_utc": datetime.now(timezone.utc).isoformat(),
                **values,
            },
            indent=2,
        )
        + "\n"
    )
    os.replace(path, CAMPAIGN / "state.json")


def require_budget(plan: dict[str, Any]) -> float:
    """Reject elapsed nonrenewable walltime or insufficient disk before stages."""
    seconds = datetime.fromisoformat(plan["deadline"]).timestamp() - time.time()
    if seconds <= 0:
        raise TimeoutError("Shared48hcampaignbudgetexpired")
    if shutil.disk_usage(CAMPAIGN).free < 150 * 1024**3:
        raise RuntimeError("Require150GiBfree; campaignheld")
    return seconds


def stage(name: str, plan: dict[str, Any]) -> None:
    """Run one source-pinned preparation stage retaining exact logs and failures."""
    argv = [sys.executable, str(CAMPAIGN / "source01" / f"{name}.py")]
    journal("intent", name, json.dumps(argv))
    with (CAMPAIGN / "controller_artifacts01" / f"{name}.log").open("x") as log:
        result = subprocess.run(
            argv,
            stdout=log,
            stderr=subprocess.STDOUT,
            timeout=min(7200, require_budget(plan)),
            check=False,
        )
    journal("outcome", name, f"exit={result.returncode}")
    result.check_returncode()


def main() -> None:
    """Execute generation, six canary predictions then finite waves after downstream gate."""
    plan = json.loads((CAMPAIGN / "pipeline_plan01.json").read_text())
    try:
        state("adopting_completed_generation", deadline=plan["deadline"])
        require_budget(plan)
        generation = CAMPAIGN / "generation/scientific_acceptance.json"
        while not generation.exists():
            time.sleep(min(30, require_budget(plan)))
        accepted = json.loads(generation.read_text())
        if accepted["accepted"] is not True or accepted["unique_count"] != 96:
            raise ValueError("Generation96notaccepted")
        stage("prepare_upstream", plan)
        up = CAMPAIGN / "upstream"
        sys.path.insert(0, str(up / "preparation_source/release02"))
        from rolling_upstream import run

        release = json.loads((up / "wave01.json").read_text())
        selected = release["candidates"][:3]
        names = {r["candidate"] for r in selected} | {"WT"}
        canary = {
            **release,
            "candidates": selected,
            "cases": [r for r in release["cases"] if r["candidate"] in names],
            "max_models": 8,
            "run": str(up / "controller_canary01"),
        }
        canary_path = up / "canary01.json"
        with canary_path.open("x") as handle:
            json.dump(canary, handle, indent=2)
        state(
            "canary_native_running",
            deadline=plan["deadline"],
            candidates=sorted(names - {"WT"}),
        )
        run(canary_path)
        state(
            "waiting_complete_canary",
            gate=release["expansion_gate"],
            deadline=plan["deadline"],
        )
        gate = Path(release["expansion_gate"])
        while not gate.exists():
            time.sleep(min(30, require_budget(plan)))
        acceptance = json.loads(gate.read_text())
        if acceptance.get("accepted") is not True or not all(
            acceptance.get(k) is True for k in FIELDS
        ):
            raise ValueError("Actualcompletecanarygatefailed")
        journal("outcome", "FullnativeAmberconfidencecanaryaccepted", str(gate))
        for wave in range(1, 3):
            require_budget(plan)
            state("running_finite_wave", wave=wave, deadline=plan["deadline"])
            run(up / f"wave{wave:02d}.json")
        state(
            "native_cohort_terminal_downstream_pending",
            deadline=plan["deadline"],
            accepted_generation=str(CAMPAIGN / "generation/scientific_acceptance.json"),
        )
    except Exception as error:
        state("failed", error=repr(error), deadline=plan["deadline"])
        journal("outcome", "Balancedcampaignstoppedexplicitfailure", repr(error))
        raise


if __name__ == "__main__":
    main()
