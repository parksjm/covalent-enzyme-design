#!/usr/bin/env python3
"""Resume only the exact idle core dispatcher after the complete90 score gate."""

from __future__ import annotations

import csv
import hashlib
from datetime import datetime, timezone
import json
import os
from pathlib import Path
import signal
import subprocess
import sys
from typing import Any

ROOT = Path("/data/jpc/covalent-enzyme-design")
OUT = ROOT / "analysis/nyl12_design_metrics_20261130"


def journal(phase: str, action: str) -> None:
    """Record the independently gated dispatcher signal."""
    subprocess.run(
        [
            sys.executable,
            str(ROOT / "scripts/record_agent_action.py"),
            "--log",
            str(ROOT / "output_agent_actions/20261021.jsonl"),
            "--agent",
            "score_first_release",
            "--phase",
            phase,
            "--action",
            action,
            "--permission-mode",
            "escalated",
            "--reason",
            "PI score-first order with lead-authorized automatic existing-pilot resume after qualified full90 completion",
            "--rollback",
            "Signal only recorded exact dispatcher; preserve original deadline and all engines",
        ],
        check=True,
    )


def verify_cohort(scores: Path) -> None:
    """Verify the exact run_cohort schema and all accepted native checkpoints.

    Args:
        scores: Immutable completed cohort output directory.
    """
    accepted = json.loads((scores / "acceptance.json").read_text())
    assert accepted["software_acceptance"] is True
    assert accepted["accepted_native_cases"] == 90
    assert accepted["protocol"] == (
        "upstream01b8a0e protein_min_d0=1A contact-union5A+8A all8 "
        "native-protomer allindividuals; whole native PA6; no postAmber PAE"
    )
    assert (
        hashlib.sha256(Path(accepted["metrics_path"]).read_bytes()).hexdigest()
        == accepted["metrics_sha256"]
    )
    progress = [
        json.loads(line)
        for line in (scores / "progress.jsonl").read_text().splitlines()
    ]
    assert len(progress) == 90 and len({item["case"] for item in progress}) == 90
    for item in progress:
        assert item["scoring_status"] == "completed_native_hashes_and_parity_accepted"
        path = scores / (item["case"] + ".json")
        assert hashlib.sha256(path.read_bytes()).hexdigest() == item["case_json_sha256"]
        case = json.loads(path.read_text())
        assert case["case"] == item["case"]
        proof = case["provenance"]
        assert proof["native_artifacts_unchanged"] is True
        for artifact in proof["artifacts"].values():
            assert (
                hashlib.sha256(Path(artifact["path"]).read_bytes()).hexdigest()
                == artifact["sha256"]
            )
        assert (
            hashlib.sha256(Path(proof["mapping_receipt"]).read_bytes()).hexdigest()
            == proof["mapping_sha256"]
        )
        assert len(case["alpha_pairs"]) == 6
        assert all(
            row["coordinate_stage"] == "native"
            for row in case["ligand_scores"] + case["alpha_pairs"]
        )
        for row in case["ligand_scores"]:
            assert row["native_cif_sha256"] == proof["artifacts"]["cif"]["sha256"]
            assert row["native_pae_sha256"] == proof["artifacts"]["pae"]["sha256"]


def release(hold: dict[str, Any]) -> None:
    """Validate complete scores/master and unchanged PID before SIGCONT."""
    scores = ROOT / "analysis/nyl12_local_ligand_scores_20261130/cohort90_results01"
    verify_cohort(scores)
    metrics = json.loads((OUT / "metrics_authoritative.json").read_text())
    assert metrics["counts"]["native_group_scored_cases"] == 90
    assert metrics["counts"]["Amber_completed"] == 90
    alpha = list(csv.DictReader((OUT / "native_protein_alpha_pairs.csv").open()))
    assert len(alpha) == 540 and len({r["case"] for r in alpha}) == 90
    groups = list(csv.DictReader((OUT / "native_group_ligand_scores.csv").open()))
    assert len({r["case"] for r in groups}) == 90
    assert all(
        r["coordinate_stage"] == "native"
        and r["native_cif_sha256"]
        and r["native_pae_sha256"]
        for r in groups
    )
    assert datetime.now(timezone.utc).timestamp() < hold["budget_expiry_unix"]
    pid = hold["pid"]
    proc = Path(f"/proc/{pid}")
    assert proc.stat().st_uid == os.getuid()
    assert (proc / "cmdline").read_bytes().decode().split("\0")[:-1] == hold["argv"]
    stat = (proc / "stat").read_text().split()
    assert stat[21] == hold["proc_start_ticks"] and stat[2] == "T"
    assert not (proc / f"task/{pid}/children").read_text().strip()
    journal(
        "intent",
        f"Full90 scorer/native provenance/AA540/master gate accepted; SIGCONT exact stopped childless PID{pid}; original deadline unchanged",
    )
    os.kill(pid, signal.SIGCONT)
    journal(
        "outcome",
        f"SIGCONT sent only verified PID{pid}; existing authorized pilot resumes within original deadline; no LigandMPNN sequences generated by gate",
    )


def main() -> None:
    """Run the finite refresh and leave the dispatcher held on any failed gate."""
    source = Path(sys.argv[1])
    status = {
        "process_state": "watching_full90_scores",
        "auto_resume_authorized": True,
        "scope": "exact core dispatcher PID1741416 only",
    }
    target = OUT / "score_first_release_status.json"
    target.write_text(json.dumps(status, indent=2) + "\n")
    try:
        subprocess.run(
            [
                sys.executable,
                str(source / "watch_nyl12_metric_refresh.py"),
                str(source),
            ],
            cwd=ROOT,
            check=True,
        )
        hold = json.loads((OUT / "core_dispatch_hold.json").read_text())
        release(hold)
    except Exception as exc:
        status.update(
            process_state="left_held_failed_or_expired_gate",
            error=f"{type(exc).__name__}: {exc}",
        )
        target.write_text(json.dumps(status, indent=2) + "\n")
        journal(
            "outcome",
            f"Score-first release did not signal dispatcher; {status['error']}",
        )
        raise
    status["process_state"] = "existing_dispatcher_resumed"
    target.write_text(json.dumps(status, indent=2) + "\n")


if __name__ == "__main__":
    main()
