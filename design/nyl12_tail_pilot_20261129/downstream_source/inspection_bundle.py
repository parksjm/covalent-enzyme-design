"""Publish a curated portable model/metrics bundle with terminal payload hashes."""

from __future__ import annotations

import csv
import hashlib
import json
from pathlib import Path
import shutil
from typing import Any

from active_site_viewer import write_active_site_loader


def publish_bundle(output: Path, report: dict[str, Any]) -> None:
    """Copy derived metrics and native score evidence into the portable bundle.

    Args:
        output: Metrics workstream root containing canonical inspection views.
        report: Explicit current native/Amber terminal or pending report.
    """
    bundle = output / "inspection"
    bundle.mkdir(parents=True, exist_ok=True)
    for filename in [
        "final_full_metrics.json",
        "native_full_metrics.json",
        "combined_sites.csv",
        "native_sites.csv",
        "native_all_amides.csv",
        "Amber_all_amides.json",
    ]:
        shutil.copy2(output / filename, bundle / filename)
    for filename in ["inspect_all_models.py", "inspect_all_models.pml"]:
        text = (output / filename).read_text()
        if filename.endswith(".py"):
            text = text.replace("'inspection/", "'")
        (bundle / filename).write_text(text)
    rmsd = output / "all_parent_RMSD"
    if rmsd.exists():
        target_rmsd = bundle / "all_parent_RMSD"
        target_rmsd.mkdir(exist_ok=True)
        for source in rmsd.iterdir():
            if source.is_file():
                shutil.copy2(source, target_rmsd / source.name)
    all_amides = json.loads((output / "Amber_all_amides.json").read_text())
    if all_amides:
        with (bundle / "Amber_all_amides.csv").open("w", newline="") as stream:
            fields = list(dict.fromkeys(k for row in all_amides for k in row))
            writer = csv.DictWriter(stream, fieldnames=fields)
            writer.writeheader()
            writer.writerows(all_amides)
    for case in report["native"]["cases"]:
        source = output / "native_ipsae2" / case["case"] / "scores.json"
        if source.exists():
            target = bundle / case["case"] / "native_ipsae2_scores.json"
            target.parent.mkdir(parents=True, exist_ok=True)
            shutil.copy2(source, target)
    lines = [
        "# Finite-cohort Nyl12 native/Amber inspection",
        "",
        f"Observed UTC: {report['observed_utc']}. State: {report['status']}.",
        "",
        "In PyMOL, change to this directory and run `@inspect_all_models.pml`.",
        "The Python loader resolves every model relative to its own location.",
        "",
        "Original native CIF files are preserved. Biological before/after PDBs",
        "use physical alpha/beta pairs AE, BF, CG, DH and beta Thr233 (mature-local1).",
        "Mapping JSONs preserve reversible labels and verify unchanged coordinates.",
        "The original topology/sequential Amber files remain on the workstation.",
        "",
        "Native confidence, including ipSAE2, belongs only to native coordinates/PAE.",
        "Both directions and all upstream d0/n0/selection/contact fields are retained",
        "in each native_ipsae2_scores.json. No confidence is recalculated after Amber.",
        "No pLDDT/ipSAE2 cutoff is treated as a PA6 activity threshold.",
        "",
        "Geometry: d1 Thr233 OG1–carbonyl C; d2 carbonyl O–Phe113 backbone N;",
        "d3 carbonyl O–Asn186 ND2; BD OG1–C–O; signed projected Herschlag phi.",
        "Approved target phi sign is +1. All three internal amides, all four ligands",
        "and all four physical sites are retained (48 comparisons/model/snapshot).",
        "Tier A: d1<=3.2; d2,d3<=3.8 Angstrom; BD90–120; phi+70–110 degrees.",
        "Tier B: d1<=3.5; d2,d3<=4.0 Angstrom; BD85–125; phi+60–125 degrees.",
        "Nearest-d1 rows are diagnostics when no one-to-one positive A/B pose exists.",
        "",
        "| Model | Native positive A/B sites | Relaxed positive A/B sites | Force | Chemistry |",
        "| --- | ---: | ---: | --- | --- |",
    ]
    amber_by_case = {c["case"]: c for c in report["Amber"]}
    for native in report["native"]["cases"]:
        amber = amber_by_case[native["case"]]
        lines.append(
            f"| {native['case']} | {native['positive_phi_AB_assigned']} | "
            f"{amber.get('after_AB', amber['status'])} | "
            f"{amber.get('force_converged', 'pending')} | "
            f"{amber.get('chemical_after_accepted', 'pending')} |"
        )
    lines.extend(
        [
            "",
            "Force convergence, covalent/stereo QC, geometry and sampling convergence are distinct.",
            "MM total energies across different mutants/ion inventories cannot rank activity.",
            "JSON is authoritative; CSV files are tabular; no MD or US settings are changed.",
            "",
        ]
    )
    (bundle / "README.md").write_text("\n".join(lines))
    if report["status"] in {"completed", "completed_with_failures"}:
        paths = sorted(
            p for p in bundle.rglob("*") if p.is_file() and p.name != "MANIFEST.sha256"
        )
        payload = "".join(
            f"{hashlib.sha256(p.read_bytes()).hexdigest()}  {p.relative_to(bundle)}\n"
            for p in paths
        )
        manifest = bundle / "MANIFEST.sha256"
        if manifest.exists() and manifest.read_text() != payload:
            raise ValueError(
                "Terminal bundle manifest already exists with different payload"
            )
        if not manifest.exists():
            manifest.write_text(payload)


def write_loader(output: Path, models: list[tuple[str, str]]) -> None:
    """Write the approved protein-camera loader with only one default object."""
    write_active_site_loader(output, models)
