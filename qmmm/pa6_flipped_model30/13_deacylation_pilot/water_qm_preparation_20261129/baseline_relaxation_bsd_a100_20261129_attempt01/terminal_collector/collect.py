"""Collect one bounded terminal receipt and reuse the existing notification CLI."""

from __future__ import annotations
from datetime import datetime, timezone
import importlib.util
import json
import logging
from pathlib import Path
import shlex
import subprocess
import time

ROOT = Path("/data/jpc/covalent-enzyme-design")
OUT = Path(__file__).parent
REMOTE = "/home/jpc/projects/covalent-enzyme-design-joint-20261129/qmmm/pa6_flipped_model30/13_deacylation_pilot/water_qm_preparation_20261129/baseline_relaxation_bsd_a100_20261129_attempt01"
SSH = [
    "ssh",
    "-i",
    "/home/jpc/.ssh/id_ed25519_aster",
    "-o",
    "IdentitiesOnly=yes",
    "-o",
    "BatchMode=yes",
    "-o",
    "StrictHostKeyChecking=yes",
    "-o",
    "ConnectTimeout=15",
    "bsd-a100",
]


def journal(phase: str, action: str) -> None:
    """Append intent/outcome before and after each collection or notification."""
    subprocess.run(
        [
            "python3",
            str(ROOT / "scripts/record_agent_action.py"),
            "--log",
            str(ROOT / "output_agent_actions/20261021.jsonl"),
            "--agent",
            "deacyl_water_terminal_collector",
            "--phase",
            phase,
            "--action",
            action,
            "--permission-mode",
            "escalated",
            "--reason",
            "PI-authorized bounded terminal collection and existing completed/error notification; no LLM or native dispatch",
            "--rollback",
            "Preserve collector and notification intent; no automatic retry on ambiguous mail; no native signals",
        ],
        check=True,
    )


def read_remote(timeout_seconds: float) -> dict:
    """Read final receipts and compact native summaries without copying arrays."""
    code = f"""from pathlib import Path
import json,hashlib
p=Path({REMOTE!r});r={{'acceptance_ready':(p/'acceptance.json').exists(),'files':{{}}}}
for name in ['acceptance.json','exit_code.txt','started_utc.txt','ended_utc.txt','postcheck.log','runner.log','engine.log','probe_acceptance.json']:
 q=p/name
 if q.exists():r['files'][name]={{'text':q.read_text(errors='replace'),'sha256':hashlib.sha256(q.read_bytes()).hexdigest()}}
q=p/'minimize.mdout'
if q.exists():r['native_output']={{'path':str(q),'sha256':hashlib.sha256(q.read_bytes()).hexdigest(),'tail_last120_lines':'\\n'.join(q.read_text(errors='replace').splitlines()[-120:])}}
print(json.dumps(r))
"""
    command = [*SSH, "python3 -c " + shlex.quote(code)]
    process = subprocess.run(
        command, capture_output=True, text=True, timeout=timeout_seconds, check=True
    )
    return json.loads(process.stdout)


def main() -> None:
    """Poll for at most20minutes; submit exactly one terminal notification attempt."""
    logging.basicConfig(level=logging.INFO)
    plan = json.loads(
        (ROOT / "configs/nyl12_continuation_20261129_release02.json").read_text()
    )
    spec = importlib.util.spec_from_file_location(
        "existing_reporter", OUT / "report_nyl12_milestones_snapshot.py"
    )
    if spec is None or spec.loader is None:
        raise RuntimeError("Missing frozen reporter helper")
    reporter = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(reporter)
    event = "error"
    message = "BSD101QM terminal collector ended before final acceptance; inspect retained receipts."
    payload = {}
    started = time.monotonic()
    count = 0
    journal(
        "intent",
        "Start one deterministic BSD101QM terminal collector:poll60s,timeout1200s,noLLM",
    )
    try:
        while time.monotonic() - started < 1200:
            count += 1
            journal("intent", f"Read BSD101QM terminal evidence poll{count}")
            payload = read_remote(
                max(1.0, min(45.0, 1200 - (time.monotonic() - started)))
            )
            (OUT / f"poll_{count:02}.json").write_text(
                json.dumps(payload, indent=2) + "\n"
            )
            journal(
                "outcome",
                f"BSD101QM poll{count}:acceptance_ready={payload['acceptance_ready']}",
            )
            if payload["acceptance_ready"]:
                for name, record in payload["files"].items():
                    (OUT.parent / name).write_text(record["text"])
                acceptance = json.loads(payload["files"]["acceptance.json"]["text"])
                chem = acceptance["chemistry"]
                good = (
                    acceptance["status"] == "completed_review_required"
                    and chem.get("acyl_retained")
                    and chem.get("original_protons_retained")
                    and chem.get("water_intact")
                    and chem.get("finite_coordinates")
                    and chem.get("box_unchanged")
                    and chem.get("frozen_max_displacement_A", 1) < 1e-6
                )
                event = "completed" if good else "error"
                message = f"Bounded BSD101QM nonreactive baseline finished; event={event}; processexit={acceptance['process']['exit_code']}; SCC={acceptance['SCC']['verified_scc_history']}; nativeforceconvergence={acceptance['force']['explicit_convergence_marker']}; chemical/protonretention={bool(good)}. No reaction path or activity claim. Evidence: {OUT.parent}/acceptance.json"
                break
            time.sleep(min(60, max(0, 1200 - (time.monotonic() - started))))
        else:
            message = "BSD101QM terminal collector reached20min deadline; inspect native job and retained latest evidence. No native signals or retries were sent."
    except Exception as exc:
        message = f"BSD101QM terminal collection error: {type(exc).__name__}: {exc}. No automatic native retry; inspect {OUT}."
        (OUT / "collection_error.json").write_text(
            json.dumps({"type": type(exc).__name__, "message": str(exc)}, indent=2)
            + "\n"
        )
    record = {
        "event": event,
        "message": message,
        "poll_count": count,
        "ended_utc": datetime.now(timezone.utc).isoformat(),
        "LLM_calls": 0,
        "native_dispatch": False,
        "notification_retries": 0,
    }
    (OUT / "terminal_result.json").write_text(json.dumps(record, indent=2) + "\n")
    journal(
        "intent",
        f"Existingmechanism-agentnotify single {event} submission; retainedintent/submissionguard; noretry",
    )
    reporter._notify(plan, {"event": event, "message": message}, OUT / "notification")
    journal(
        "outcome",
        f"Terminal collector finished; existing notification CLI accepted one {event} submission; inbox delivery unconfirmed",
    )


if __name__ == "__main__":
    main()
