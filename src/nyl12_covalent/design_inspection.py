"""Publish immutable canonical models with explicit structural review gates."""

from __future__ import annotations

import csv
import hashlib
import json
import os
import re
import shutil
from collections import defaultdict
from datetime import UTC, datetime
from pathlib import Path
from typing import Any

from nyl12_covalent.design_inspection_tables import compact, site_rows
from nyl12_covalent.design_inspection_registers import enrich

SITES = ("AE", "BF", "CG", "DH")


def digest(path: Path) -> str:
    """Return the SHA-256 identity of a file."""
    with path.open("rb") as handle:
        return hashlib.file_digest(handle, "sha256").hexdigest()


def load(path: Path) -> dict[str, Any]:
    """Read an authoritative JSON object."""
    return json.loads(path.read_text())


def validate_pdb(path: Path) -> None:
    """Require canonical biological chain numbering and four substrate molecules."""
    residues: dict[str, set[int]] = defaultdict(set)
    ligands: set[str] = set()
    for line in path.read_text().splitlines():
        if line.startswith(("ATOM  ", "HETATM")):
            chain, name = line[21], line[17:20].strip()
            if chain in "ABCDEFGH":
                residues[chain].add(int(line[22:26]))
            elif name not in {"WAT", "HOH", "NA", "CL"}:
                ligands.add(chain)
    for chain in "ABCDEFGH":
        expected = set(range(1, 233) if chain in "ABCD" else range(233, 329))
        if residues[chain] != expected:
            raise ValueError(f"Invalid canonical numbering: {path} chain {chain}")
    if ligands != set("IJKL"):
        raise ValueError(f"Expected native canonical substrate IDs I–L: {path}")


def qualify(
    case: dict[str, Any], amber: dict[str, Any], minimum: int
) -> dict[str, Any]:
    """Validate one fully postprocessed model and flatten registered geometry."""
    required = (
        "native_physically_accepted",
        "force_converged",
        "chemical_accepted",
        "assembly_accepted",
    )
    if any(case.get(key) is not True for key in required):
        raise ValueError(
            "native/Amber chemical, stereochemical, force or assembly gate"
        )
    confidence = ["native_confidence_protein_iptm"] + [
        f"native_contact5_{ligand}_score_12" for ligand in "IJKL"
    ]
    if any(case.get(key) in (None, "", "not_available") for key in confidence):
        raise ValueError("missing native confidence/contact-union evidence")
    receipt = Path(case["acceptance_receipt"])
    acceptance = load(receipt)
    if acceptance.get("case") != case["case"] or amber["case"] != case["case"]:
        raise ValueError("case identity mismatch")
    for key in (
        "native_accepted",
        "force_converged",
        "chemical_after_accepted",
        "endpoint_assembly_accepted",
    ):
        if acceptance.get(key) is not True:
            raise ValueError(f"Acceptance receipt failed: {key}")
    view = amber["biological_views"]["after"]
    source = Path(view["destination"])
    if digest(source) != view["destination_sha256"]:
        raise ValueError("canonical export identity mismatch")
    if view.get("coordinates_and_other_fields_identical") is not True:
        raise ValueError("canonical export mapping unverified")
    validate_pdb(source)
    result = {k: v for k, v in case.items() if k != "sites"}
    sites = [s for s in case["sites"] if s["stage"] == "Amber_relaxed"]
    if len(sites) != 4 or {s["site"] for s in sites} != set(SITES):
        raise ValueError("missing/duplicate physical sites")
    for site in sites:
        if site["tier"] in ("A", "B") and (
            float(site["herschlag_phi"]) <= 0
            or str(site["amide_geometry_valid"]) != "True"
        ):
            raise ValueError("registered tier contradicts positive phi/amide gate")
        for key, value in site.items():
            if key not in ("case", "stage"):
                result[f"{site['site']}_{key}"] = value
    result["AB_sites"] = sum(s["tier"] in ("A", "B") for s in sites)
    result["A_sites"] = sum(s["tier"] == "A" for s in sites)
    if result["AB_sites"] < minimum:
        raise ValueError("fewer than required positive-phi Tier A/B sites")
    result.update(
        source_pdb=str(source),
        source_pdb_sha256=digest(source),
        acceptance_receipt_sha256=digest(receipt),
        confidence_filter_status="uncalibrated_review_required",
        pool="geometry_pass_confidence_review",
        tier_A_only_view=result["A_sites"] >= 1,
        AAAA_view=result["A_sites"] == 4,
    )
    enrich(result, amber)
    return result


def write_csv(path: Path, rows: list[dict[str, Any]]) -> None:
    """Write a deterministic union-column CSV without hiding missing evidence."""
    columns = list(dict.fromkeys(key for row in rows for key in row)) or ["case"]
    with path.open("w", newline="") as handle:
        writer = csv.DictWriter(handle, fieldnames=columns)
        writer.writeheader()
        writer.writerows(rows)


def publish(config_path: Path, root: Path) -> Path:
    """Publish qualified allowlisted reports into an atomic current snapshot.

    Args:
        config_path: Exact allowlist of ranking and accepted report pairs.
        root: Private inspection root retaining immutable snapshots.

    Returns:
        Newly published immutable snapshot directory.
    """
    config = load(config_path)
    rows, excluded, summaries, inputs = (
        [],
        [],
        [],
        {str(config_path): digest(config_path)},
    )
    seen: set[str] = set()
    for entry in config["sources"]:
        ranking, report = Path(entry["ranking"]), Path(entry["report"])
        if not ranking.exists() or not report.exists():
            excluded.append(
                {"case": entry["name"], "reason": "pending qualified report"}
            )
            continue
        rank, data = load(ranking), load(report)
        if rank.get("target_phi_sign") != 1 or data.get("target_phi_sign") != 1:
            raise ValueError("Only registered positive-phi reports are allowed")
        inputs.update({str(ranking): digest(ranking), str(report): digest(report)})
        metrics_path = ranking.parent / "metrics_authoritative.json"
        groups, alphas = [], []
        if metrics_path.exists():
            metrics = load(metrics_path)
            inputs[str(metrics_path)] = digest(metrics_path)
            groups = metrics.get("native_group_scores", [])
            alphas = metrics.get("native_alpha_pairs", [])
        native = {a["case"]: a for a in data["native"]["cases"]}
        by_case = {a["case"]: a for a in data["Amber"]}
        lead = {a["candidate"]: a for a in rank["ranked"]}
        for case in rank["cases"]:
            identifier = case["case"]
            if identifier in seen:
                continue
            case = dict(case)
            for group in groups:
                if group["case"] == identifier and group["group_kind"] == "contact5":
                    if group.get("coordinate_stage") != "native":
                        raise ValueError("Contact-union score is not native")
                    cif = Path(native[identifier]["native_cif"])
                    if digest(cif) != group["native_cif_sha256"]:
                        raise ValueError(
                            "Native confidence structure identity mismatch"
                        )
                    ligand = group["ligand_native"]
                    for key in ("score_12", "score_21", "n0_12", "d0_12"):
                        case[f"native_contact5_{ligand}_{key}"] = group[key]
                    case[f"native_contact5_{ligand}_native_cif_sha256"] = group[
                        "native_cif_sha256"
                    ]
                    case[f"native_contact5_{ligand}_native_pae_sha256"] = group[
                        "native_pae_sha256"
                    ]
            for pair in alphas:
                if pair["case"] == identifier:
                    label = pair["chn1"] + pair["chn2"]
                    for key in ("ipsae12", "ipsae21", "native_iptm12", "native_iptm21"):
                        case[f"native_alpha_{label}_{key}"] = pair.get(key)
            if identifier in native:
                case["native_cif"] = native[identifier]["native_cif"]
                case["native_cif_sha256"] = digest(Path(case["native_cif"]))
            try:
                row = qualify(case, by_case[identifier], config["minimum_AB_sites"])
            except (KeyError, ValueError, FileNotFoundError) as error:
                excluded.append(
                    {"case": identifier, "source": entry["name"], "reason": str(error)}
                )
                continue
            attributes = by_case[identifier].get("cohort_attributes", {})
            if row["candidate"].startswith(("balanced_", "full_", "fullctl_")):
                profile = attributes["profile_id"]
                flags = {
                    "combined": "T9var-L235var",
                    "combined91": "T9var-L235var",
                    "core14": "T9var-L235var",
                    "control101": "T9fix-L235fix",
                    "tail9_only": "T9var-L235fix",
                    "L235_only": "T9fix-L235var",
                }
                row["informative_alias"] = (
                    f"N12-v{attributes['mask_count']}-{flags[profile]}-{row['candidate']}"
                )
            row["cohort"] = entry["name"]
            row["robust_paired_seed_lead"] = case["candidate"] in lead
            row["source_report"] = str(report)
            row["source_report_sha256"] = inputs[str(report)]
            rows.append(row)
            seen.add(identifier)
        for item in rank["ranked"] + rank["rejections"] + rank.get("WT_benchmark", []):
            summaries.append({**item, "cohort": entry["name"]})
    now = datetime.now(UTC).strftime("%Y%m%dT%H%M%S%fZ")
    output = root / "snapshots" / now
    output.mkdir(parents=True)
    for row in rows:
        alias = row.get("informative_alias") or row["candidate"]
        if not re.fullmatch(r"[A-Za-z0-9_.-]+", alias):
            raise ValueError("Unsafe or unregistered alias")
        relative = (
            Path("WT" if row["candidate"] == "WT" else "models")
            / f"{alias}_seed_{row['seed']}.pdb"
        )
        destination = output / relative
        destination.parent.mkdir(exist_ok=True)
        shutil.copyfile(row["source_pdb"], destination)
        row["inspection_pdb"] = str(relative)
    models = [r for r in rows if r["candidate"] != "WT"]
    write_csv(
        output / "model_metrics_full.csv",
        [{k: v for k, v in r.items() if k != "register_all_amides"} for r in models],
    )
    write_csv(
        output / "all_amide_registers.csv",
        [
            {"case": r["case"], **amide}
            for r in models
            for amide in r["register_all_amides"]
        ],
    )
    write_csv(output / "model_metrics.csv", [compact(r) for r in models])
    write_csv(output / "site_metrics.csv", site_rows(models))
    write_csv(
        output / "WT_metrics.csv", [compact(r) for r in rows if r["candidate"] == "WT"]
    )
    write_csv(
        output / "TierA_models.csv",
        [compact(r) for r in models if r["tier_A_only_view"]],
    )
    write_csv(
        output / "AAAA_models.csv", [compact(r) for r in models if r["AAAA_view"]]
    )
    unique_summaries = {item["candidate"]: item for item in summaries}
    write_csv(output / "sequence_summary.csv", list(unique_summaries.values()))
    write_csv(output / "pending_or_rejected.csv", excluded)
    metadata = {
        "observed_utc": now,
        "source_sha256": inputs,
        "models": len(models),
        "WT": len(rows) - len(models),
        "policy": config,
        "confidence_filter_status": "uncalibrated_review_required",
    }
    (output / "inspection_authoritative.json").write_text(
        json.dumps(metadata, indent=2) + "\n"
    )
    (output / "README.md").write_text(
        "# Canonical Nyl12 inspection\n\n"
        "Every model passes native chemistry/stereochemistry/assembly and Amber force, "
        "chemistry/assembly checks plus registered positive-phi A/B geometry. "
        "Native confidence and contact-union evidence are required but no calibrated "
        "numerical confidence gate exists: confidence_filter_status=uncalibrated_review_required. "
        "These models require review; no activity claim is made.\n\n"
        "A–D residues 1–232; E–H residues 233–328 (Thr233); I–L substrates. "
        "These reused biological exports are distinct from sequential Amber numbering. "
        "Native confidence belongs to original native predictions, never Amber coordinates. "
        "Source paths and SHA-256 identities are in model_metrics.csv. WT is separate. "
        "TierA_models.csv requires ≥1 A; AAAA_models.csv requires four A sites. "
        "Robust paired-seed status is separate from individual-model inclusion.\n"
    )
    files = sorted(p for p in output.rglob("*") if p.is_file())
    (output / "MANIFEST.sha256").write_text(
        "".join(f"{digest(p)}  {p.relative_to(output)}\n" for p in files)
    )
    (output / "TRANSFER_FILES.txt").write_text(
        "".join(f"{p.relative_to(output)}\n" for p in files)
        + "MANIFEST.sha256\nTRANSFER_FILES.txt\n"
    )
    temporary = root / f".current-{now}"
    temporary.symlink_to(output.relative_to(root), target_is_directory=True)
    os.replace(temporary, root / "current")
    return output
