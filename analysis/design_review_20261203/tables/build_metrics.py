"""Build private metrics from one immutable ranking checkpoint, without rescoring."""

from __future__ import annotations

import argparse
from collections import Counter, defaultdict
import csv
import hashlib
from itertools import combinations
import json
import logging
from pathlib import Path
import shutil
import sys
from typing import Any

LOGGER = logging.getLogger(__name__)
CONFIDENCE = (
    "complex_ipde",
    "complex_iplddt",
    "complex_pde",
    "complex_plddt",
    "confidence_score",
    "iptm",
    "ligand_iptm",
    "protein_iptm",
    "ptm",
)
FILES = (
    "paired_cases.csv",
    "site_details.csv",
    "native_confidence.csv",
    "native_ligand_contacts.csv",
    "protein_interfaces.csv",
    "all_sequence_status.csv",
)


def digest(path: Path) -> str:
    """Return the SHA256 of a file."""
    return hashlib.sha256(path.read_bytes()).hexdigest()


def read_csv(path: Path) -> list[dict[str, str]]:
    """Read typed-as-text CSV records without converting missing values to zero."""
    with path.open(newline="") as stream:
        return list(csv.DictReader(stream))


def write_csv(path: Path, rows: list[dict[str, Any]]) -> None:
    """Write independent numeric columns and JSON-encode structured annotations."""
    columns = list(dict.fromkeys(k for r in rows for k in r))
    with path.open("w", newline="") as stream:
        writer = csv.DictWriter(stream, fieldnames=columns)
        writer.writeheader()
        writer.writerows(
            {
                k: json.dumps(v, sort_keys=True) if isinstance(v, (dict, list)) else v
                for k, v in row.items()
            }
            for row in rows
        )


def primary(row: dict[str, Any]) -> dict[str, Any]:
    """Select readable primary metrics; companion CSVs retain full detail."""
    keys = [
        "case",
        "candidate",
        "informative_alias",
        "seed",
        "state",
        "A_sites",
        "AB_sites",
        "mutable_positions_per_precursor",
        "actual_substitutions_per_precursor",
        "precursor_sequence_1_328",
        "sequence_sha256",
        "boltz_iptm",
        "boltz_protein_iptm",
    ]
    keys.extend(f"native_{k}" for k in CONFIDENCE if k not in ("iptm", "protein_iptm"))
    for site in ("AE", "BF", "CG", "DH"):
        keys.extend(
            f"{site}_{key}"
            for key in (
                "d1",
                "d2",
                "d3",
                "a_bd",
                "herschlag_phi",
                "tier",
                "register_label",
                "ligand",
                "carbonyl_c",
                "carbonyl_o",
                "leaving_n",
            )
        )
    for ligand in "IJKL":
        keys.extend(
            f"native_{ligand}_contact5_{key}"
            for key in ("score_12", "score_21", "protein_chains")
        )
    keys.extend(
        [
            "Amber_backbone_RMSD_maximum_bin_primary_01",
            "catalytic_RMSD_median",
            "native_physically_accepted",
            "force_converged",
            "chemical_accepted",
            "assembly_accepted",
            "protection_status",
            "target_phi_sign",
            "inspection_pdb",
        ]
    )
    return {key: row[key] for key in keys}


def sequence(metadata: dict[str, Any], expected: str) -> str:
    """Validate canonical precursor identity against ranking sequence SHA256."""
    alpha, beta = metadata["alpha_sequence"], metadata["beta_sequence"]
    result = alpha + beta
    if len(alpha) != 232 or len(beta) != 96:
        raise ValueError("Expected canonical 232+96 residue precursor")
    if hashlib.sha256(result.encode()).hexdigest() != expected:
        raise ValueError("Precursor sequence disagrees with ranking sequence SHA256")
    return result


def build(ranking: Path, output: Path, root: Path) -> None:
    """Export accepted endpoints with exact native confidence and provenance.

    Args:
        ranking: Immutable checkpoint directory, never the mutable current symlink.
        output: Private output directory.
        root: Repository root containing qualified frozen release.
    """
    ranking = ranking.resolve()
    output.mkdir(parents=True, exist_ok=True)
    hashes: dict[str, str] = {}

    def track(path: Path) -> Path:
        path = path.resolve()
        hashes[str(path)] = digest(path)
        return path

    def load(path: Path) -> Any:
        return json.loads(track(path).read_text())

    inputs = output / "input_snapshot"
    inputs.mkdir(exist_ok=True)
    for name in FILES:
        shutil.copy2(track(ranking / name), inputs / name)
    frozen = output / "frozen" / "nyl12_covalent"
    frozen.mkdir(parents=True, exist_ok=True)
    release = (
        root
        / "analysis/nyl12_design_inspection312_20261202/publisher_release01/src/nyl12_covalent"
    )
    for name in (
        "active_site_geometry",
        "relay_any_amide",
        "pa6_register_topology",
        "design_inspection_registers",
    ):
        shutil.copy2(track(release / f"{name}.py"), frozen / f"{name}.py")
    (frozen / "__init__.py").write_text(
        '"""Source-pinned qualified evidence readers."""\n'
    )
    assembly = (
        root
        / "analysis/paired_design_ranking_312_20261202/follower_release01/source/nyl12_covalent/design_assembly_confidence.py"
    )
    shutil.copy2(track(assembly), frozen / assembly.name)
    graph = (
        root
        / "design/nyl12_ligandmpnn_pilot/boltz_validation/configuration/whole_l4_source.mol2"
    )
    shutil.copy2(track(graph), output / "whole_l4_source.mol2")
    sys.path.insert(0, str(output / "frozen"))
    from nyl12_covalent import design_inspection_registers as registers
    from nyl12_covalent.design_assembly_confidence import interface_rows

    registers.GRAPH = output / "whole_l4_source.mol2"
    cases = read_csv(inputs / "paired_cases.csv")
    statuses = {r["candidate"]: r for r in read_csv(inputs / "all_sequence_status.csv")}
    reports: dict[str, list[dict[str, str]]] = defaultdict(list)
    for case in cases:
        if case["state"] == "complete":
            reports[case["source_report"]].append(case)
    models, confidence, contacts, interfaces, site_records = [], [], [], [], []
    for source, selected in reports.items():
        report = load(Path(source))
        if report["target_phi_sign"] != 1:
            raise ValueError("Expected PI-approved positive phi report")
        native = {r["case"]: r for r in report["native"]["cases"]}
        amber = {r["case"]: r for r in report["Amber"]}
        metrics_path = Path(source).parent / "metrics_authoritative.json"
        registered_backfills = {
            "tail48_run04": root
            / "analysis/nyl12_design_ranking_20261130/run04/frozen_inputs/metrics_authoritative.json",
            "core16": root
            / "analysis/nyl12_design_inspection/confidence_backfill/core16_attempt03/metrics/metrics_authoritative.json",
            "fullctl8": root
            / "analysis/nyl12_design_inspection/confidence_backfill/fullctl8_attempt03/metrics/metrics_authoritative.json",
        }
        cohort_name = selected[0]["source_cohort"]
        if cohort_name in registered_backfills:
            metrics_path = registered_backfills[cohort_name]
        metrics = load(metrics_path)
        groups: dict[str, list[dict[str, Any]]] = defaultdict(list)
        for group in metrics["native_group_scores"]:
            groups[group["case"]].append(group)
        manifest = load(Path(report["cohort_manifest"]))
        metadata = {r["case_id"]: r for r in manifest["cases"]}
        for case in selected:
            identifier = case["case"]
            endpoint, prediction = amber[identifier], native[identifier]
            receipt = load(Path(case["acceptance_receipt"]))
            flags = (
                "native_accepted",
                "force_converged",
                "chemical_after_accepted",
                "endpoint_assembly_accepted",
            )
            if receipt["case"] != identifier or not all(
                receipt[k] is True for k in flags
            ):
                raise ValueError(f"Acceptance mismatch: {identifier}")
            cohort = endpoint["cohort_attributes"]
            seq = sequence(cohort, statuses[case["candidate"]]["sequence_sha256"])
            if identifier in metadata:
                sequence(metadata[identifier], hashlib.sha256(seq.encode()).hexdigest())
            view = endpoint["biological_views"]["after"]
            pdb = track(Path(view["destination"]))
            if digest(pdb) != view["destination_sha256"]:
                raise ValueError(f"Canonical PDB hash mismatch: {identifier}")
            row = {
                k: case[k]
                for k in (
                    "case",
                    "candidate",
                    "seed",
                    "informative_alias",
                    "state",
                    "mutable_positions_per_precursor",
                    "actual_substitutions_per_precursor",
                    "native_physically_accepted",
                    "force_converged",
                    "chemical_accepted",
                    "assembly_accepted",
                    "Amber_backbone_RMSD_maximum_bin_primary_01",
                    "catalytic_RMSD_median",
                )
            }
            row["protection_status"] = (
                "not_applicable_WT"
                if case["candidate"] == "WT"
                else statuses[case["candidate"]]["protection_status"]
            )
            row.update(
                precursor_sequence_1_328=seq,
                sequence_sha256=hashlib.sha256(seq.encode()).hexdigest(),
                source_report=source,
                source_report_sha256=hashes[str(Path(source).resolve())],
                acceptance_receipt=case["acceptance_receipt"],
                inspection_pdb=str(pdb),
                inspection_pdb_sha256=digest(pdb),
                target_phi_sign=1,
                confidence_stage="native_prediction",
                geometry_stage="Amber_relaxed",
            )
            for key in (
                "mutable_positions_per_precursor",
                "actual_substitutions_per_precursor",
            ):
                if row[key] == "null":
                    row[key] = None
            row["mutable_positions_status"] = (
                "not_applicable_WT" if case["candidate"] == "WT" else "registered_mask"
            )
            native_cif = Path(prediction["native_cif"])
            confidence_json = native_cif.with_name(f"confidence_{native_cif.stem}.json")
            raw_confidence = load(confidence_json)
            conf = prediction["native_confidence"]
            if any(raw_confidence[key] != conf[key] for key in CONFIDENCE):
                raise ValueError(
                    f"Native confidence report/raw JSON mismatch: {identifier}"
                )
            row["native_confidence_json"] = str(confidence_json)
            row["native_confidence_json_sha256"] = digest(confidence_json)
            if set(conf) != set(CONFIDENCE):
                raise ValueError(f"Unexpected scalar confidence fields: {identifier}")
            row.update({f"native_{k}": conf[k] for k in CONFIDENCE})
            row.update(boltz_iptm=conf["iptm"], boltz_protein_iptm=conf["protein_iptm"])
            confidence.append({"case": identifier, **conf})
            for entry in endpoint["sites"]:
                site = entry["full_geometry"]
                label = site["site"]
                row.update({f"{label}_{k}": v for k, v in site.items()})
            track(Path(endpoint["relaxed_pdb"]).parent / "geometry_any_amide.json")
            track(
                Path(endpoint["receipt"]).parent
                / "amber/native_identity_acceptance.json"
            )
            row["source_pdb"] = str(pdb)
            registers.enrich(row, endpoint)
            row.pop("register_all_amides")
            row.pop("source_pdb")
            row["AB_sites"] = sum(
                row[f"{s}_tier"] in ("A", "B") for s in ("AE", "BF", "CG", "DH")
            )
            row["A_sites"] = sum(
                row[f"{s}_tier"] == "A" for s in ("AE", "BF", "CG", "DH")
            )
            for short, long in zip("ABCD", ("AE", "BF", "CG", "DH"), strict=True):
                site_records.append(
                    {
                        "case": identifier,
                        "site": short,
                        "physical_site": long,
                        **{
                            k[len(long) + 1 :]: v
                            for k, v in row.items()
                            if k.startswith(long + "_")
                        },
                    }
                )
            scores = load(Path(prediction["ipsae2_scores"]))
            common = {
                "case": identifier,
                "candidate": case["candidate"],
                "seed": case["seed"],
                "coordinate_stage": "native",
            }
            detail = interface_rows(scores, [s["summary"] for s in prediction["sites"]])
            for left, right in combinations(sorted(prediction["physical_pairing"]), 2):
                matches = [
                    r
                    for r in scores["runs"]["chain_pairs"]["rows"]
                    if r["raw"]["chn1"] == left and r["raw"]["chn2"] == right
                ]
                if len(matches) != 1:
                    raise ValueError("Nonunique alpha interface")
                score = matches[0]
                detail.append(
                    {
                        "interface_kind": "alpha_alpha",
                        "physical_interface": f"{left}/{right}",
                        "direction12": f"{left}->{right}",
                        "direction21": f"{right}->{left}",
                        "ipsae2_12": score["ipsae12"],
                        "ipsae2_21": score["ipsae21"],
                    }
                )
            for interface in detail:
                prefix = f"native_{interface['interface_kind']}_{interface['physical_interface'].replace('/', '_')}"
                for direction in ("12", "21"):
                    row[f"{prefix}_ipsae2_{direction}"] = interface[
                        f"ipsae2_{direction}"
                    ]
                    row[f"{prefix}_direction{direction}"] = interface[
                        f"direction{direction}"
                    ]
                interfaces.append({**common, **interface})
            for group in groups[identifier]:
                chains = "+".join(group["protein_chains"])
                suffix = (
                    f"_{chains}"
                    if group["group_kind"] in ("individual", "native_pair_all")
                    else ""
                )
                prefix = (
                    f"native_{group['ligand_native']}_{group['group_kind']}{suffix}"
                )
                row[f"{prefix}_score_status"] = group["score_status"]
                row[f"{prefix}_protein_chains"] = group["protein_chains"]
                for key in ("score_12", "score_21", "n0_12", "n0_21", "d0_12", "d0_21"):
                    row[f"{prefix}_{key}"] = group.get(key)
                contacts.append(
                    {
                        **common,
                        **group,
                        "direction12": "protein_aligned_to_ligand",
                        "direction21": "ligand_aligned_to_protein",
                    }
                )
            row["native_contact_group_rows"] = len(groups[identifier])
            models.append(row)
    models.sort(key=lambda r: (r["candidate"] != "WT", r["candidate"], r["seed"]))
    for name, rows in [
        ("model_metrics", [primary(row) for row in models]),
        ("case_status", cases),
        ("sequence_status", list(statuses.values())),
        ("native_confidence", confidence),
        ("native_ligand_contacts", contacts),
        ("protein_interfaces", interfaces),
        ("site_metrics", site_records),
    ]:
        write_csv(output / f"{name}.csv", rows)
    summary = {
        "ranking_snapshot": str(ranking),
        "model_rows": len(models),
        "WT_rows": sum(r["candidate"] == "WT" for r in models),
        "case_states": dict(Counter(c["state"] for c in cases)),
        "sequences": len(statuses),
        "confidence_rows": len(confidence),
        "protein_interface_rows": len(interfaces),
        "ligand_contact_rows": len(contacts),
        "source_hashes": hashes,
    }
    (output / "provenance.json").write_text(
        json.dumps(summary, indent=2, sort_keys=True) + "\n"
    )
    LOGGER.info(
        "Exported %d accepted complete models including both WT seeds", len(models)
    )


if __name__ == "__main__":
    logging.basicConfig(level=logging.INFO)
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--ranking", type=Path, required=True)
    parser.add_argument("--output", type=Path, required=True)
    parser.add_argument("--root", type=Path, required=True)
    args = parser.parse_args()
    build(args.ranking, args.output, args.root)
