"""Collect completed cases using the existing source-pinned qualified callbacks."""

from __future__ import annotations

import json
import os
import subprocess
from datetime import UTC, datetime
from pathlib import Path
from typing import Any

from nyl12_covalent.design_inspection import digest, load


def collect_ready(
    config: dict[str, Any], root: Path, python: str
) -> list[dict[str, str]]:
    """Collect newly accepted finite cases without changing campaign jobs.

    Args:
        config: Explicit source03 producer configuration and immutable source hashes.
        root: Private inspection output root.
        python: Existing qualified environment interpreter.

    Returns:
        Immutable report entries for successful new and previous batches.
    """
    if not config:
        return []
    for name, expected in config["source_sha256"].items():
        if digest(Path(name)) != expected:
            raise ValueError(f"Qualified callback changed: {name}")
    source, release = Path(config["source"]), Path(config["release"])
    spec = load(release / "builder_spec.json")
    metadata = load(release / "cohort_metadata.json")
    batches = root / "incremental"
    batches.mkdir(exist_ok=True)
    completed = set()
    entries = []
    for path in sorted(batches.glob("*/complete.json")):
        receipt = load(path)
        entries.append(receipt["entry"])
        completed.update(receipt["cases"])
    ready, controls = [], []
    for item in metadata["cases"]:
        name = item["case_id"]
        prerequisites = [
            Path(spec["amber_root"]) / name / "scientific_acceptance.json",
            Path(spec["native_root"]) / name / "assessment.json",
            Path(spec["metrics_root"]) / "native_ipsae2" / name / "scores.json",
        ]
        if all(p.exists() for p in prerequisites):
            receipt = load(prerequisites[0])
            if all(
                receipt.get(k) is True
                for k in (
                    "native_accepted",
                    "force_converged",
                    "chemical_after_accepted",
                    "endpoint_assembly_accepted",
                )
            ):
                if name not in completed:
                    ready.append(item)
                elif item["candidate"] == "WT":
                    controls.append(item)
    if not ready:
        return entries
    ready += controls
    if not any(item["candidate"] == "WT" for item in ready):
        raise ValueError("Qualified WT benchmark is required in incremental batches")
    batch = batches / datetime.now(UTC).strftime("%Y%m%dT%H%M%S%fZ")
    batch.mkdir()
    native, metrics = batch / "native", batch / "metrics"
    native.mkdir()
    (metrics / "native_ipsae2").mkdir(parents=True)
    for item in ready:
        name = item["case_id"]
        (native / name).symlink_to(Path(spec["native_root"]) / name)
        (metrics / "native_ipsae2" / name).symlink_to(
            Path(spec["metrics_root"]) / "native_ipsae2" / name
        )
    (batch / "cohort_metadata.json").write_text(
        json.dumps({**metadata, "cases": ready})
    )
    arguments = spec["metrics_arguments"]
    parent = arguments[arguments.index("--parent-manifest") + 1]
    commands = [
        [
            python,
            str(source / "runtime/metrics/final_metrics.py"),
            "--native-root",
            str(native),
            "--amber-root",
            spec["amber_root"],
            "--output",
            str(metrics),
            "--cohort-manifest",
            str(batch / "cohort_metadata.json"),
            "--parent-manifest",
            parent,
            "--source-parents",
            str(release / "source_parents.json"),
            "--expected-cases",
            str(len(ready)),
        ],
        [
            config["score_python"],
            str(source / "run_cohort.py"),
            "--metrics",
            str(metrics / "final_full_metrics.json"),
            "--output",
            str(metrics / "contact_union"),
        ],
        [
            python,
            "-c",
            'import sys; from pathlib import Path; from publish import publish; publish(Path(sys.argv[1]), {"cases": [None]*int(sys.argv[2])})',
            str(batch),
            str(len(ready)),
        ],
    ]
    (batch / "commands.json").write_text(json.dumps(commands, indent=2))
    env = {
        **os.environ,
        "OMP_NUM_THREADS": "1",
        "MKL_NUM_THREADS": "1",
        "OPENBLAS_NUM_THREADS": "1",
        "CUDA_VISIBLE_DEVICES": "",
        "PYTHONPATH": os.pathsep.join(
            (str(source / "frozen_source"), str(source / "runtime/src"), str(source))
        ),
    }
    for index, command in enumerate(commands):
        with (batch / f"step_{index}.log").open("x") as handle:
            subprocess.run(
                command,
                env=env,
                stdout=handle,
                stderr=subprocess.STDOUT,
                timeout=1800,
                check=True,
            )
    entry = {
        "name": f"balanced144_incremental_{batch.name}",
        "ranking": str(metrics / "ranking_authoritative.json"),
        "report": str(metrics / "final_full_metrics.json"),
    }
    receipt = {
        "cases": [r["case_id"] for r in ready],
        "entry": entry,
        "source_sha256": config["source_sha256"],
        "prerequisite_receipts_sha256": {
            str(
                Path(spec["amber_root"]) / r["case_id"] / "scientific_acceptance.json"
            ): digest(
                Path(spec["amber_root"]) / r["case_id"] / "scientific_acceptance.json"
            )
            for r in ready
        },
    }
    (batch / "complete.json").write_text(json.dumps(receipt, indent=2))
    return [*entries, entry]


def backfill_reports(
    config: dict[str, Any], root: Path, python: str
) -> list[dict[str, str]]:
    """Backfill native confidence for explicitly registered completed cohorts."""
    source = Path(config["source"])
    entries = []
    for cohort in config.get("backfill", []):
        original = Path(cohort["report"])
        report = load(original)
        work = root / "confidence_backfill" / (cohort["name"] + "_attempt03")
        metrics = work / "metrics"
        entry = {
            "name": cohort["name"],
            "ranking": str(metrics / "ranking_authoritative.json"),
            "report": str(original),
        }
        entries.append(entry)
        if Path(entry["ranking"]).exists():
            continue
        work.mkdir(parents=True, exist_ok=True)
        metrics.mkdir(exist_ok=True)
        for name in (
            "final_full_metrics.json",
            "native_all_amides.csv",
            "Amber_all_amides.json",
            "all_parent_RMSD",
        ):
            target = metrics / name
            if not target.exists():
                target.symlink_to(
                    original.parent / name,
                    target_is_directory=name == "all_parent_RMSD",
                )
        metadata = {
            "cases": [
                r["cohort_attributes"]
                for r in report["Amber"]
                if r.get("cohort_attributes")
            ]
        }
        (work / "cohort_metadata.json").write_text(json.dumps(metadata))
        env = {
            **os.environ,
            "OMP_NUM_THREADS": "1",
            "OPENBLAS_NUM_THREADS": "1",
            "MKL_NUM_THREADS": "1",
            "CUDA_VISIBLE_DEVICES": "",
            "PYTHONPATH": os.pathsep.join(
                (
                    str(source / "frozen_source"),
                    str(source / "runtime/src"),
                    str(source),
                )
            ),
        }
        commands = [
            [
                config["score_python"],
                str(source / "run_cohort.py"),
                "--metrics",
                str(original),
                "--output",
                str(metrics / "contact_union"),
            ],
            [
                python,
                "-c",
                'import sys; from pathlib import Path; from publish import publish; publish(Path(sys.argv[1]), {"cases": [None]*int(sys.argv[2])})',
                str(work),
                str(len(metadata["cases"])),
            ],
        ]
        (work / "commands.json").write_text(json.dumps(commands, indent=2))
        for index, command in enumerate(commands):
            with (work / f"step_{index}.log").open("x") as handle:
                subprocess.run(
                    command,
                    env=env,
                    stdout=handle,
                    stderr=subprocess.STDOUT,
                    timeout=3600,
                    check=True,
                )
    return entries
