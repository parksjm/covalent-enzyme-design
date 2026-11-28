"""Bounded latest106 point milestones; conditional uncertainty is queued separately."""

from __future__ import annotations
import json
import subprocess
import sys
import time
from pathlib import Path
import numpy as np
from boundary_collect import WORK, ready
from latest_collect import collect_latest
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
            "latest106_milestones",
            "--phase",
            phase,
            "--action",
            action,
            "--permission-mode",
            "escalated",
            "--reason",
            "Authorized latest106 derived sampling milestone",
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
    folder = WORK / f"checkpoint_boundary{horizon:02d}ps_latest100"
    folder.mkdir()
    data = collect_latest(horizon, folder)
    report, _, _, weights = point(data)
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
            new_boundary_horizon_ps=horizon,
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
            WORK / f"ci_request_boundary{horizon:02d}ps.json",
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
                f"Inspect accepted latest106 common{horizon}ps boundary milestone",
            )
            verify()
            if ready(horizon):
                journal("outcome", f"Allsix accepted{horizon}ps prefixes ready")
                break
            write(
                WORK / "monitor_state.json",
                dict(
                    status="waiting_for_boundary_prefixes",
                    common_boundary_ps=horizon,
                    completed=completed,
                    poll_seconds=300,
                    native_changes=False,
                ),
            )
            journal(
                "outcome",
                f"Waiting normally for common{horizon}ps accepted boundary production",
            )
            if time.monotonic() > deadline:
                raise TimeoutError("Authorized72h latest106 monitor limit")
            time.sleep(300)
        journal(
            "intent",
            f"Fit latestaccepted100 plus six boundary{horizon}ps; actualmain metadata",
        )
        publish(horizon)
        completed.append(horizon)
        journal(
            "outcome",
            f"Published latest106 boundary{horizon}ps point/support; CI queued only at15/30ps",
        )
    write(
        WORK / "monitor_state.json",
        dict(status="complete", completed=completed, native_changes=False),
    )


if __name__ == "__main__":
    main()
