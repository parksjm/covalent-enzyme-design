"""Refresh a downsampled relay viewer from one explicit accepted PMF freeze."""

from __future__ import annotations

import argparse
from collections import Counter
import json
import logging
from pathlib import Path
import shlex
import shutil
import subprocess
import sys

from movie_checks import sha

WORK = Path(__file__).resolve().parent
BASE = Path(
    "/data/jpc/covalent-enzyme-design/qmmm/pa6_flipped_model30/12_nterminal_relay/umbrella_sampling/full_path_300K"
)
ROOT = BASE.parents[4]
SSH = ["ssh", "-i", "/home/jpc/.ssh/id_ed25519_aster", "-o", "BatchMode=yes"]


def run(args: list[str], **kwargs: object) -> subprocess.CompletedProcess:
    """Execute an explicit command and fail on any error."""
    return subprocess.run(args, check=True, **kwargs)


def journal(phase: str, action: str) -> None:
    """Append a bounded action record before or after dependent work."""
    run(
        [
            sys.executable,
            str(ROOT / "scripts/record_agent_action.py"),
            "--log",
            str(ROOT / "output_agent_actions/20261021.jsonl"),
            "--agent",
            "vmd_refresh_1800",
            "--phase",
            phase,
            "--permission-mode",
            "escalated",
            "--action",
            action,
            "--reason",
            "PI authorized immutable accepted-pool VMD refresh",
            "--rollback",
            "Preserve attempt; restore prior current/latest_verified symlinks only",
        ]
    )


def prepare(freeze: Path, old: Path, horizon: int) -> dict:
    """Select two accepted snapshots for each newly eligible two-CV history."""
    sources = json.loads((freeze / "sources.json").read_text())
    previous = json.loads((old / "manifest.json").read_text())
    old_states = {row["state_id"] for row in previous["frame_plan"]}
    states = {row["state_id"]: row for row in sources["states"]}
    if not old_states <= states.keys():
        raise ValueError("Cached movie contains histories absent from freeze")
    histories = [
        dict(
            state_id=s["state_id"],
            group=s["group"],
            window=s["window"],
            production_horizon_ps=s["production_horizon_ps"],
            retained_frames=s["retained_frames"],
        )
        for s in sources["states"]
    ]
    proofs = sources["proofs"]
    blocks = []
    for state_id in states.keys() - old_states:
        state = states[state_id]
        if state["production_horizon_ps"] != horizon or state["discard_once_ps"] != 5:
            raise ValueError(
                "New-history horizon differs from explicit reviewed target"
            )
        matches = [p for p in proofs if p["state_id"] == state_id]
        if len(matches) != horizon // 5:
            raise ValueError(f"Accepted production receipt count differs: {state_id}")
        ordered = sorted(
            matches,
            key=lambda p: p.get("native_path", p.get("path", p.get("receipt", ""))),
        )
        for index, proof in enumerate(ordered[1:], start=1):
            receipt = proof.get("native_path", proof.get("path", proof.get("receipt")))
            if not receipt or not proof.get("receipt_sha256"):
                raise ValueError("Missing native source receipt identity")
            blocks.append(
                dict(
                    path=receipt,
                    receipt_sha256=proof["receipt_sha256"],
                    state_id=state_id,
                    group=state["group"],
                    window=state["window"],
                    production_start_ps=index * 5,
                    host="azalea",
                )
            )
    blocks.sort(key=lambda b: b["state_id"])
    prior_plan = json.loads(
        (BASE / "analysis/all_history_movie_20261129/plan.json").read_text()
    )
    plan = dict(
        topology=prior_plan["topology"],
        native_topology_sha256=prior_plan["native_topology_sha256"],
        frozen_sources_sha256=sha(freeze / "sources.json"),
        freeze_dir=str(freeze),
        old_bundle=str(old),
        histories=histories,
        blocks=blocks,
        expected_frames=previous["frames"] + 2 * len(blocks),
        prior_frames=previous["frames"],
        new_history_horizon_ps=horizon,
        cohort_history_counts=dict(Counter(h["group"] for h in histories)),
    )
    (WORK / "plan.json").write_text(json.dumps(plan, indent=2) + "\n")
    return plan


def main() -> None:
    """Prepare and execute one source-pinned immutable viewer publication."""
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--freeze-dir", type=Path, required=True)
    parser.add_argument("--horizon-ps", type=int, choices=[10, 15], required=True)
    parser.add_argument("--run-dir", type=Path)
    parser.add_argument(
        "--old-bundle",
        type=Path,
        default=BASE / "vmd_progress/verified_all122_sordered_20261129_002",
    )
    parser.add_argument(
        "--publication-name",
        required=True,
    )
    args = parser.parse_args()
    if args.run_dir:
        journal("intent", f"Create source-pinned movie attempt at {args.run_dir}")
        args.run_dir.mkdir(parents=True)
        for name in [
            "run_refresh.py",
            "publish_movie.py",
            "export_host.py",
            "repair_dcd_cell_metadata.py",
            "reference_manifest.json",
            "movie_checks.py",
            "ordering.py",
            "test_neb_us_movie_loading.py",
        ]:
            shutil.copy2(WORK / name, args.run_dir / name)
        journal("outcome", f"Copied exact source snapshot to {args.run_dir}")
        run(
            [
                sys.executable,
                str(args.run_dir / "run_refresh.py"),
                "--freeze-dir",
                str(args.freeze_dir),
                "--horizon-ps",
                str(args.horizon_ps),
                "--old-bundle",
                str(args.old_bundle),
                "--publication-name",
                args.publication_name,
            ]
        )
        return
    journal(
        "intent",
        f"Prepare movie plan from {args.freeze_dir}; reuse {args.old_bundle}; new native snapshots on Azalea only",
    )
    plan = prepare(
        args.freeze_dir.resolve(), args.old_bundle.resolve(), args.horizon_ps
    )
    files = [
        WORK / name
        for name in [
            "plan.json",
            "export_host.py",
            "repair_dcd_cell_metadata.py",
            "reference_manifest.json",
        ]
    ]
    run(SSH + ["azalea", shlex.join(["mkdir", "-p", str(WORK)])])
    run(["rsync", "-a", "-e", shlex.join(SSH), *map(str, files), f"azalea:{WORK}/"])
    journal(
        "outcome",
        f"Frozen {len(plan['histories'])} histories; {len(plan['blocks'])} new retained blocks; plan sha256 {sha(WORK / 'plan.json')}",
    )
    journal(
        "intent",
        "Run existing qualified native exporter on Azalea with nice19, one CPU; collect only stripped DCD/manifest; no US processes modified",
    )
    command = [
        "env",
        "OMP_NUM_THREADS=1",
        "OPENBLAS_NUM_THREADS=1",
        "MKL_NUM_THREADS=1",
        "LD_LIBRARY_PATH=/data/jpc/code/ambertools26/venv/lib",
        "PYTHONPATH="
        + str(BASE / "analysis/all_history_movie_20261129/source_snapshot/src"),
        "nice",
        "-n",
        "19",
        "/data/jpc/code/ambertools26/venv/bin/python",
        str(WORK / "export_host.py"),
        "--host",
        "azalea",
    ]
    result = subprocess.run(
        SSH + ["azalea", shlex.join(command)],
        capture_output=True,
        text=True,
        check=False,
    )
    (WORK / "native_export.log").write_text(result.stdout + result.stderr)
    result.check_returncode()
    destination = WORK / "export_azalea"
    destination.mkdir()
    run(
        [
            "rsync",
            "-a",
            "-e",
            shlex.join(SSH),
            f"azalea:{destination}/part.dcd",
            f"azalea:{destination}/manifest.json",
            str(destination) + "/",
        ]
    )
    journal(
        "outcome",
        f"Native Azalea exporter completed; stripped trajectory sha256 {sha(destination / 'part.dcd')}",
    )
    from publish_movie import publish

    publish(plan, args.publication_name)


if __name__ == "__main__":
    logging.basicConfig(level=logging.INFO, format="%(levelname)s %(message)s")
    main()
