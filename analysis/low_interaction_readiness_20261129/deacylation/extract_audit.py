"""Snapshot accepted hydration reports without modifying native campaigns."""

from __future__ import annotations

import csv
from datetime import datetime, timezone
import hashlib
import json
import logging
import os
from pathlib import Path
import shutil
import subprocess
from typing import Any

import numpy as np
from scipy.io import netcdf_file

ROOT = Path("/data/jpc/covalent-enzyme-design")
BASE = ROOT / "qmmm/pa6_flipped_model30/13_deacylation_pilot/hydration_reconnaissance"
OUT = Path(__file__).parent


def digest(path: Path) -> str:
    """Return a file SHA-256 hash."""
    h = hashlib.sha256()
    with path.open("rb") as stream:
        for block in iter(lambda: stream.read(1024 * 1024), b""):
            h.update(block)
    return h.hexdigest()


def load(path: Path) -> dict[str, Any]:
    """Read explicit JSON evidence."""
    return json.loads(path.read_text())


def main() -> None:
    """Extract existing scientific evidence and capture current process state."""
    logging.basicConfig(level=logging.INFO)
    manifest: dict[str, str] = {}
    campaigns = []
    for base in [BASE, *sorted(p for p in (BASE / "replicas").iterdir() if p.is_dir())]:
        name = base.name
        dest = OUT / "source_proofs" / name
        dest.mkdir(parents=True, exist_ok=True)
        paths = [
            base / "analysis/report.json",
            base / "analysis/report.md",
            base / "analysis/source_manifest.json",
            base / "analysis/per_frame_metrics.csv",
            *base.glob("extend_*/status.json"),
            *base.glob("extend_*/scientific_acceptance.json"),
            *base.glob("extend_*/postprocess.json"),
            *base.glob("*completion.json"),
            *base.glob("replica_execution.json"),
            *base.glob("replica_plan.json"),
            *base.glob("root_review.json"),
            *base.glob("*job/status.json"),
        ]
        for path in paths:
            manifest[str(path)] = digest(path)
            target = dest / path.relative_to(base)
            target.parent.mkdir(parents=True, exist_ok=True)
            shutil.copyfile(path, target)
        report = load(base / "analysis/report.json")
        rows = list(csv.DictReader((base / "analysis/per_frame_metrics.csv").open()))
        plan_path = base / "replica_plan.json"
        plan = load(plan_path) if plan_path.exists() else None
        statuses = {
            p.parent.name: load(p) for p in sorted(base.glob("extend_*/status.json"))
        }
        accepted = [k for k, v in statuses.items() if v["status"] == "accepted"]
        analyzed = [s["stage"] for s in report["trajectory_sources"]]
        assert all(s in analyzed for s in accepted), (
            "Accepted data need geometry refresh"
        )
        new_segments = [
            s for s in (plan["segment_names"] if plan else accepted) if s in accepted
        ]
        unique_rows = [r for r in rows if plan is None or r["stage"] in new_segments]
        nearest = [r for r in unique_rows if r["is_frame_nearest"] == "True"]
        best = min(nearest, key=lambda r: float(r["O_C_A"]))
        stage_rows = [
            r
            for r in rows
            if r["stage"] == best["stage"] and r["is_frame_nearest"] == "True"
        ]
        native_frame = [r["frame_index"] for r in stage_rows].index(best["frame_index"])
        trajectory = base / best["stage"] / "trajectory.nc"
        with netcdf_file(trajectory, "r", mmap=False) as nc:
            xyz = np.array(nc.variables["coordinates"][native_frame], dtype=float)
        bonds = {
            label: float(np.linalg.norm(xyz[a - 1] - xyz[b - 1]))
            for label, a, b in [
                ("Nalpha_H1_A", 13905, 13906),
                ("Nalpha_H2_A", 13905, 13907),
                ("Nleave_HG1_A", 19929, 13917),
                ("Nleave_HN_A", 19929, 19937),
                ("OG1_HG1_A", 13916, 13917),
            ]
        }
        near = sum(r["is_near_attack"] == "True" for r in unique_rows)
        assert (
            near
            == sum(w["near_attack_frame_count"] for w in report["top5_waters"])
            == 0
        )
        campaigns.append(
            {
                "name": name,
                "base": str(base),
                "fork_time_ps": plan["fork_time_ps"] if plan else 0,
                "accepted_horizon_ps": max(float(r["time_ps"]) for r in rows),
                "distinct_added_ps": 5 * len(new_segments) if plan else 101,
                "unique_saved_frames": len(nearest),
                "new_accepted_segments": new_segments,
                "status_by_segment": {k: v["status"] for k, v in statuses.items()},
                "all_accepted_segments_analyzed": True,
                "near_attack_water_frames": near,
                "near_attack_longest_saved_run_ps": 0,
                "best_new_sampling_row": best,
                "best_native_frame_1based": native_frame + 1,
                "best_native_trajectory": str(trajectory),
                "best_native_proton_distances": bonds,
                "C_OG1_range_A": [
                    min(float(r["C_OG1_A"]) for r in nearest),
                    max(float(r["C_OG1_A"]) for r in nearest),
                ],
                "C_Nleaving_range_A": [
                    min(float(r["C_Nleaving_A"]) for r in nearest),
                    max(float(r["C_Nleaving_A"]) for r in nearest),
                ],
                "latest_acceptance": load(
                    base / accepted[-1] / "scientific_acceptance.json"
                ),
                "execution": load(base / "replica_execution.json")
                if plan
                else load(base / "continuation_101ps_completion.json"),
            }
        )
    process_text = subprocess.check_output(
        [
            "ps",
            "-p",
            "1027528,1034754,3521848,3521855",
            "-o",
            "pid,ppid,stat,pcpu,lstart,args",
        ],
        text=True,
    )
    (OUT / "native_processes.txt").write_text(process_text)
    processes = []
    for pid in [1027528, 1034754]:
        cwd = Path(os.readlink(f"/proc/{pid}/cwd"))
        mdinfo = (cwd / "mdinfo").read_text()
        (OUT / f"native_{pid}_mdinfo.txt").write_text(mdinfo)
        processes.append(
            {
                "pid": pid,
                "cwd": str(cwd),
                "exe": os.readlink(f"/proc/{pid}/exe"),
                "cmdline": Path(f"/proc/{pid}/cmdline")
                .read_bytes()
                .replace(b"\0", b" ")
                .decode(),
                "stat": Path(f"/proc/{pid}/stat").read_text(),
            }
        )
    endpoint = BASE.parent / "endpoint_water_audit.json"
    manifest[str(endpoint)] = digest(endpoint)
    shutil.copyfile(endpoint, OUT / "source_proofs/endpoint_water_audit.json")
    summary = {
        "observed_utc": datetime.now(timezone.utc).isoformat(),
        "campaigns": campaigns,
        "distinct_accepted_ps": sum(c["distinct_added_ps"] for c in campaigns),
        "distinct_saved_frames_including_original_endpoint": sum(
            c["unique_saved_frames"] for c in campaigns
        ),
        "criteria": load(BASE / "analysis/report.json")["criteria"],
        "native_processes": processes,
        "endpoint_audit": load(endpoint),
        "water_treatment": "All waters remain MM, including WAT23286; no QM attack or proton transfer possible for them.",
        "limitations": [
            "Zero near-attack observations; this is not a converged hydration probability or exclusion proof.",
            "MD is not a stationary-point force-convergence calculation.",
            "Existing analysis criteria incorrectly call Nalpha protonated; accepted inventory is neutral NH2.",
            "Topology-bond-derived Nleaving_H list omits transferred HG1; native coordinate checks above explicitly include HG1.",
            "Shared prefixes are excluded from additional independent branch sampling; branches remain correlated at fork.",
        ],
    }
    (OUT / "audit.json").write_text(json.dumps(summary, indent=2) + "\n")
    manifest[str(Path(__file__))] = digest(Path(__file__))
    (OUT / "source_manifest.json").write_text(
        json.dumps({"sha256": manifest}, indent=2) + "\n"
    )
    logging.info(
        "Saved audit: %s distinct ps, %s unique frames",
        summary["distinct_accepted_ps"],
        summary["distinct_saved_frames_including_original_endpoint"],
    )


if __name__ == "__main__":
    main()
