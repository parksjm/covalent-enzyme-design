"""Bounded attack_tail_integrated point milestones; conditional uncertainty is queued separately."""

from __future__ import annotations
import json
import subprocess
import sys
import time
from pathlib import Path
import numpy as np
from tail_collect import WORK, ready
from tail_collect import collect_tail as collect_latest
from nyl12_covalent.relay_pooled_estimator import point
from nyl12_covalent.relay_pooled_analysis import write
from nyl12_covalent.relay_umbrella_analysis_io import digest

ROOT = Path("/data/jpc/covalent-enzyme-design")


def journal(phase: str, action: str) -> None:
    """Append required action record, failing closed on logging errors."""
    subprocess.run(
        [
            sys.executable,
            str(ROOT / "scripts/record_agent_action.py"),
            "--log",
            str(ROOT / "output_agent_actions/20261021.jsonl"),
            "--agent",
            "attack_tail_integrated_milestones",
            "--phase",
            phase,
            "--action",
            action,
            "--permission-mode",
            "escalated",
            "--reason",
            "Authorized attack_tail_integrated derived sampling milestone",
            "--rollback",
            "Preserve all derived attempts; existing MD and monitors untouched",
        ],
        check=True,
    )


def verify() -> None:
    """Validate pinned immutable analysis code before every milestone."""
    for path, expected in json.loads(
        (WORK / "source_manifest.json").read_text()
    ).items():
        if digest(Path(path)) != expected:
            raise ValueError("Pinned analysis source changed: " + path)


def publish(horizon: int) -> None:
    """Publish an exact current100-plus6 point, then queue meaningful CI milestone."""
    folder = WORK / f"checkpoint_tail{horizon:02d}ps_latest_all"
    folder.mkdir()
    data = collect_latest(horizon, folder)
    report, definitions, _, weights = point(data)
    from tail_plot import publish_plot

    publish_plot(report, definitions, data, horizon)
    write(folder / "point.json", report)
    write(
        folder / "sources.json",
        {k: v for k, v in data.items() if k not in ("q", "counts")},
    )
    np.savez_compressed(
        folder / "weights.npz",
        q=data["q"],
        counts=data["counts"],
        logweights=weights,
        f_k=report["f_k"],
    )
    if not report["connected"]:
        raise ValueError("Latest106 overlap graph disconnected")
    write(
        folder / "acceptance.json",
        dict(
            process_complete=True,
            native_parity_validated=True,
            exact_native_order=True,
            actual_main_horizon_ps=data["actual_main_horizon_ps"],
            independent_histories=data["independent_histories"],
            unique_bias_potentials=data["unique_bias_potentials"],
            cohort_horizons_ps=data["cohort_horizons_ps"],
            bootstrap_count_eligible=data["bootstrap_eligible"],
            sampling_converged=False,
        ),
    )
    write(
        folder / "payload_sha256.json",
        {p.name: digest(p) for p in folder.iterdir() if p.is_file()},
    )
    if horizon in (15, 30):
        if not data["bootstrap_eligible"]:
            raise ValueError("Declared uncertainty milestone failed actual count gate")
        write(
            WORK / f"ci_request_newcohorts{horizon:02d}ps.json",
            dict(
                checkpoint=str(folder),
                chunk_frames=[100, 50],
                replicates=200,
                workers=2,
                scope="Conditional pointwise95%; not convergence proof",
            ),
        )


def main() -> None:
    """Check only declared common horizons with five-minute deterministic polling."""
    deadline = time.monotonic() + 72 * 3600
    completed = []
    for horizon in (10, 15, 20, 25, 30):
        while True:
            journal(
                "intent",
                f"Inspect accepted attack_tail_integrated common{horizon}ps boundary milestone",
            )
            verify()
            if ready(horizon):
                journal(
                    "outcome",
                    f"All registered new cohorts accepted{horizon}ps prefixes ready",
                )
                break
            write(
                WORK / "monitor_state.json",
                dict(
                    status="waiting_for_all_registered_native_prefixes",
                    common_new_cohort_ps=horizon,
                    completed=completed,
                    poll_seconds=300,
                    native_changes=False,
                ),
            )
            journal(
                "outcome",
                f"Waiting normally for common{horizon}ps accepted registered new-cohort production",
            )
            if time.monotonic() > deadline:
                raise TimeoutError("Authorized72h attack_tail_integrated monitor limit")
            time.sleep(300)
        journal(
            "intent",
            f"Fit latestaccepted100 plus old boundary and all registered new cohorts at {horizon}ps; actualmain metadata",
        )
        publish(horizon)
        completed.append(horizon)
        journal(
            "outcome",
            f"Published attack_tail_integrated newcohorts{horizon}ps point/support; CI queued only at15/30ps",
        )
    write(
        WORK / "monitor_state.json",
        dict(status="complete", completed=completed, native_changes=False),
    )


if __name__ == "__main__":
    main()
