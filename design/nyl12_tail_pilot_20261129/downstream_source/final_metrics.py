"""Collect native confidence and independent Amber geometry at bounded checkpoints."""

from __future__ import annotations

import argparse
from collections import Counter
import csv
from datetime import datetime, timezone
import json
import logging
import os
import shutil
from pathlib import Path
import subprocess
import sys
import time
from typing import Any

from relaxed_metrics import summarize_relaxed_sites
from cohort_metrics import load_cohort, collect_rmsd
from biological_views import export_biological
from inspection_bundle import publish_bundle, write_loader

HERE = Path(__file__).resolve().parent
OUT = HERE
EXPECTED_CASES = 6
TERMINAL_CASE_MANIFEST: Path | None = None
COHORT_MANIFEST: Path | None = None
PARENT_MANIFEST: Path | None = None
SOURCE_PARENTS: Path | None = None
RUN = OUT.parent
AMBER = RUN.parent / "amber_followthrough_20261129_attempt01"
ROOT = next(p for p in OUT.parents if (p / "pyproject.toml").exists())


def read(path: Path) -> dict[str, Any]:
    """Read an authoritative object without substituting missing scientific inputs."""
    return json.loads(path.read_text())


def save(path: Path, value: Any) -> None:
    """Publish derived JSON atomically."""
    temporary = path.with_suffix(".tmp")
    temporary.write_text(
        json.dumps(value, indent=2, sort_keys=True, allow_nan=False) + "\n"
    )
    temporary.replace(path)


def journal(phase: str, action: str) -> None:
    """Record each bounded collection before and after derived mutations."""
    subprocess.run(
        [
            str(ROOT / ".venv/bin/python"),
            str(ROOT / "scripts/record_agent_action.py"),
            "--log",
            str(ROOT / "output_agent_actions/20261021.jsonl"),
            "--agent",
            "tail_pilot_final_metrics",
            "--phase",
            phase,
            "--action",
            action,
            "--permission-mode",
            "escalated",
            "--reason",
            "Automatic finite-cohort confidence/geometry collection; no scientific jobs changed",
            "--rollback",
            "Derived report can be regenerated; preserve original scientific evidence",
        ],
        check=True,
    )


def collect() -> dict[str, Any]:
    """Publish available evidence and separate process/scientific acceptance."""
    available_cases = sorted(p.parent.name for p in RUN.glob("*/assessment.json"))
    terminal_cases = {}
    if TERMINAL_CASE_MANIFEST is not None:
        manifest = read(TERMINAL_CASE_MANIFEST)
        terminal_cases = {case["case_id"]: case for case in manifest["cases"]}
        if len(terminal_cases) != EXPECTED_CASES or any(
            c["status"] not in {"completed", "failed"} for c in terminal_cases.values()
        ):
            raise ValueError(
                "Terminal manifest must identify every expected case and terminal state"
            )
    cases = sorted(terminal_cases) if terminal_cases else available_cases
    if len(cases) != EXPECTED_CASES:
        raise ValueError("Exactly the expected finite cohort is required")
    metadata = load_cohort(COHORT_MANIFEST, EXPECTED_CASES)
    if metadata and set(cases) != set(metadata):
        raise ValueError("Observed/terminal cases differ from explicit cohort manifest")
    OUT.mkdir(parents=True, exist_ok=True)
    journal("intent", "Collect bounded finite-cohort native/Amber metrics checkpoint")
    process = subprocess.run(
        [
            sys.executable,
            str(HERE / "render_metrics.py"),
            "--native-root",
            str(RUN),
            "--output",
            str(OUT),
            "--expected-cases",
            str(EXPECTED_CASES),
            *(["--allow-incomplete"] if terminal_cases else []),
        ],
        capture_output=True,
        text=True,
        check=False,
    )
    native = read(OUT / "native_full_metrics.json")
    native_by_case = {c["case"]: c for c in native["cases"]}
    rows, all_rows, reports, pml, failures = [], [], [], [], []
    failure_counts = {"A": Counter(), "B": Counter()}
    for case in cases:
        if case in terminal_cases and terminal_cases[case]["status"] == "failed":
            failure = {
                "case": case,
                "status": "failed_process",
                "terminal_case": terminal_cases[case],
            }
            failures.append(failure)
            if (
                case not in native_by_case
                or not (AMBER / case / "scientific_acceptance.json").exists()
            ):
                reports.append(failure)
                continue
        if case not in native_by_case:
            failure = {"case": case, "status": "failed_missing_native_assessment"}
            reports.append(failure)
            failures.append(failure)
            continue
        n = native_by_case[case]
        native_copy = OUT / "inspection" / case / "original_native.cif"
        native_copy.parent.mkdir(parents=True, exist_ok=True)
        shutil.copy2(n["native_cif"], native_copy)
        pml.append((str(native_copy.relative_to(OUT)), f"{case}_native"))
        for site in n["sites"]:
            rows.append({"stage": "native", **site["summary"]})
        receipt = AMBER / case / "scientific_acceptance.json"
        terminal_path = AMBER / case / "execution_terminal.json"
        if (
            not receipt.exists()
            and terminal_path.exists()
            and read(terminal_path).get("exit_status") not in (0, None)
        ):
            failure = {
                "case": case,
                "status": "failed_process",
                "receipt": str(terminal_path),
            }
            reports.append(failure)
            failures.append(failure)
            continue
        if not receipt.exists():
            process_receipt = AMBER / case / "amber/relaxation/process_acceptance.json"
            if (
                process_receipt.exists()
                and read(process_receipt).get("status") == "failed"
            ):
                failure = {
                    "case": case,
                    "status": "failed_process",
                    "receipt": str(process_receipt),
                }
                failures.append(failure)
                reports.append(failure)
                continue
            reports.append(
                {
                    "case": case,
                    "status": "pending_Amber_acceptance",
                    "receipt": str(receipt),
                }
            )
            continue
        a = read(receipt)
        after = a["postprocess"]["snapshots"]["after"]
        before = a["postprocess"]["snapshots"]["before"]
        if after["target_phi_sign"] != 1 or len(after["all_amide_site_rows"]) != 48:
            raise ValueError(f"Invalid positive-phi/all-amide coverage: {case}")
        model = (
            AMBER
            / case
            / "postprocess/canonical_before_after"
            / f"{case}_after/canonical_mature_local.pdb"
        )
        if not model.exists():
            raise FileNotFoundError(model)
        views = {}
        for snapshot in ("before", "after"):
            source_view = (
                model.parent.parent
                / f"{case}_{snapshot}"
                / "canonical_mature_local.pdb"
            )
            target = OUT / "inspection" / case / f"{snapshot}_biological_Thr233.pdb"
            views[snapshot] = export_biological(source_view, target)
            established = source_view.with_name("canonical_precursor.pdb")
            if established.exists():
                expected = [
                    line
                    for line in established.read_text().splitlines()
                    if line.startswith(("ATOM  ", "HETATM"))
                ]
                actual = [
                    line
                    for line in target.read_text().splitlines()
                    if line.startswith(("ATOM  ", "HETATM"))
                ]
                if expected != actual:
                    raise ValueError(
                        "Biological view differs from qualified canonical precursor"
                    )
                shutil.copy2(established, target)
            pml.append((str(target.relative_to(OUT)), f"{case}_{snapshot}_biological"))
        relaxed_rows, selected, changes = summarize_relaxed_sites(
            case, n["native_cif"], after, before, model, failure_counts
        )
        rows.extend(relaxed_rows)
        all_rows.extend(
            {"case": case, "stage": "Amber_relaxed", **r}
            for r in after["all_amide_site_rows"]
        )
        reports.append(
            {
                "case": case,
                "cohort_attributes": metadata.get(case),
                "status": "completed",
                "receipt": str(receipt),
                "force_converged": a["force_converged"],
                "chemical_after_accepted": a["chemical_after_accepted"],
                "relaxation": a["relaxation"],
                "before_AB": before["assigned_ab_count"],
                "after_AB": after["assigned_ab_count"],
                "sites": selected,
                "site_pass_changes": changes,
                "relaxed_pdb": str(model),
                "biological_views": views,
            }
        )
    pending = [c["case"] for c in reports if c["status"] == "pending_Amber_acceptance"]
    if terminal_cases:
        native_process = {"exit_status": 0}
    elif (OUT / "job/status.json").exists():
        native_process = read(OUT / "job/status.json")
    else:
        completed = all(
            (OUT / "native_ipsae2" / case / "scores.json").exists() for case in cases
        )
        native_process = {"exit_status": 0 if completed else None}
    native_terminal = native_process["exit_status"] is not None
    if native_terminal and native_process["exit_status"] != 0:
        failures.append(
            {"stage": "native_scoring", "exit_status": native_process["exit_status"]}
        )
    if process.returncode:
        failures.append(
            {
                "stage": "native_render",
                "returncode": process.returncode,
                "stderr": process.stderr,
            }
        )
    result = {
        "status": "pending"
        if pending or not native_terminal
        else ("completed_with_failures" if failures else "completed"),
        "observed_utc": datetime.now(timezone.utc).isoformat(),
        "target_phi_sign": 1,
        "cohort_manifest": str(COHORT_MANIFEST),
        "cohort_attributes": metadata,
        "generation_observations": read(COHORT_MANIFEST)["generation_observations"],
        "expected_cases": EXPECTED_CASES,
        "native": native,
        "Amber": reports,
        "pending_Amber": pending,
        "failures": failures,
        "Amber_selected_sites_failure_counts": failure_counts,
        "native_confidence_is_postrelaxation_confidence": False,
        "interpretation": "Confidence is native only. Amber geometry, chemistry and force convergence are separate. MM energies cannot rank different mutants or activity.",
    }
    native["cohort_attributes"] = metadata
    for row in [*rows, *all_rows]:
        attributes = metadata[row["case"]]
        row.update(
            candidate=attributes["candidate"],
            profile_ids="|".join(attributes.get("profile_ids", [])),
            source_parents="|".join(attributes.get("source_parents", [])),
            mutation_count=attributes.get("mutation_count", 0),
        )
    fields = list(dict.fromkeys(k for row in rows for k in row))
    with (OUT / "combined_sites.csv").open("w", newline="") as stream:
        writer = csv.DictWriter(stream, fieldnames=fields)
        writer.writeheader()
        writer.writerows(rows)
    save(OUT / "Amber_all_amides.json", all_rows)
    write_loader(OUT, pml)
    if result["status"] in {"completed", "completed_with_failures"}:
        result["all_parent_RMSD"] = collect_rmsd(
            Path(os.environ["NYL12_QUALIFIED_CALLBACK_ROOT"]),
            OUT,
            AMBER,
            reports,
            PARENT_MANIFEST,
            SOURCE_PARENTS,
        )
    save(OUT / "native_full_metrics.json", native)
    save(OUT / "final_full_metrics.json", result)
    publish_bundle(OUT, result)
    journal(
        "outcome",
        f"Final metrics checkpoint status={result['status']}; Amber_completed={sum(c['status'] == 'completed' for c in reports)}; native_score_exit={native_process['exit_status']}; failures={failures}",
    )
    return result


def main() -> None:
    """Poll bounded terminal evidence without launching or modifying scientific jobs."""
    global RUN, AMBER, OUT, EXPECTED_CASES, TERMINAL_CASE_MANIFEST
    global COHORT_MANIFEST, PARENT_MANIFEST, SOURCE_PARENTS
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--terminal-case-manifest", type=Path)
    parser.add_argument("--cohort-manifest", type=Path, required=True)
    parser.add_argument("--parent-manifest", type=Path, required=True)
    parser.add_argument("--source-parents", type=Path, required=True)
    parser.add_argument("--native-root", type=Path, default=RUN)
    parser.add_argument("--amber-root", type=Path, default=AMBER)
    parser.add_argument("--output", type=Path, default=OUT)
    parser.add_argument("--expected-cases", type=int, required=True)
    parser.add_argument("--watch", action="store_true")
    parser.add_argument("--deadline-seconds", type=float, default=43200.0)
    parser.add_argument("--interval", type=float, default=60.0)
    args = parser.parse_args()
    COHORT_MANIFEST, PARENT_MANIFEST, SOURCE_PARENTS = (
        args.cohort_manifest,
        args.parent_manifest,
        args.source_parents,
    )
    RUN, AMBER, OUT, EXPECTED_CASES = (
        args.native_root,
        args.amber_root,
        args.output,
        args.expected_cases,
    )
    TERMINAL_CASE_MANIFEST = args.terminal_case_manifest
    end = time.monotonic() + args.deadline_seconds
    while True:
        result = collect()
        if result["status"] != "pending" or not args.watch:
            break
        if time.monotonic() >= end:
            raise TimeoutError(
                "Final metrics pending at bounded deadline; scientific workers left unchanged"
            )
        time.sleep(args.interval)


if __name__ == "__main__":
    logging.basicConfig(level=logging.INFO)
    main()
