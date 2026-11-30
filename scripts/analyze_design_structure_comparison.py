#!/usr/bin/env python3
"""Audit mapped native/Amber proteins against explicit design TS parents."""

from __future__ import annotations

import argparse
import csv
from datetime import datetime, timezone
import hashlib
import json
import logging
from pathlib import Path
import sys

import numpy as np

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "src"))

from nyl12_covalent.design_structure_comparison import compare, read_protein  # noqa: E402


def digest(path: Path) -> str:
    """Return the SHA-256 of an input artifact."""
    return hashlib.sha256(path.read_bytes()).hexdigest()


def write_csv(path: Path, rows: list[dict]) -> None:
    """Write a nonempty homogeneous result table."""
    with path.open("w", newline="") as handle:
        writer = csv.DictWriter(handle, fieldnames=list(rows[0]))
        writer.writeheader()
        writer.writerows(rows)


def run(
    manifest: Path,
    inspection: Path,
    output: Path,
    source_parents: Path,
    expected_models: int,
) -> dict:
    """Write strict canonical backbone/site comparisons and source provenance.

    Args:
        manifest: Three-state generation manifest defining the TS parents.
        inspection: Existing model inspection directory.
        output: New output directory; existing outputs are rejected.
        source_parents: Required JSON mapping every variant to parent ID or null.
        expected_models: Explicit positive model count acceptance gate.

    Returns:
        Authoritative JSON report, also serialized under output.
    """
    output.mkdir(parents=True, exist_ok=False)
    inputs = {
        str(manifest): digest(manifest),
        str(source_parents): digest(source_parents),
    }
    templates = json.loads(manifest.read_text())["templates"]
    refs = {}
    for template in templates:
        path = Path(template["pdb"])
        inputs[str(path)] = digest(path)
        refs[template["id"]] = read_protein(path, mature_local=True)
    models = sorted(inspection.glob("*/before_biological_Thr233.pdb"))
    if expected_models < 1 or len(models) != expected_models:
        raise ValueError(f"Expected {expected_models} models, found {len(models)}")
    source_parent = json.loads(source_parents.read_text())
    variants = {p.parent.name.rsplit("_seed_", 1)[0] for p in models}
    if not isinstance(source_parent, dict) or set(source_parent) != variants:
        raise ValueError(
            "Source-parent mapping must specify every inspected variant exactly"
        )
    if any(
        parent is not None and parent not in refs for parent in source_parent.values()
    ):
        raise ValueError("Source-parent mapping references an unknown template")
    if "WT" in source_parent and source_parent["WT"] is not None:
        raise ValueError("WT source parent must be explicit null")
    records, summary, site_rows, residue_rows, atom_rows = [], [], [], [], []
    for before in models:
        model = before.parent.name
        variant = model.rsplit("_seed_", 1)[0]
        pairing = before.parent / "physical_pairing.json"
        receipt = json.loads(pairing.read_text())
        inputs[str(pairing)] = digest(pairing)
        if not receipt["physical_pairs_verified"] or receipt["physical_pairs"] != dict(
            zip("ABCD", "EFGH", strict=True)
        ):
            raise ValueError(f"Unqualified physical pairing: {model}")
        for state, filename in [
            ("native", "before_biological_Thr233.pdb"),
            ("Amber", "after_biological_Thr233.pdb"),
        ]:
            path = before.parent / filename
            map_path = path.with_suffix(".mapping.json")
            mapping = json.loads(map_path.read_text())["biological_to_mature_local"]
            for chain in "ABCDEFGH":
                for number in range(1, 233) if chain in "ABCD" else range(233, 329):
                    local = number if chain in "ABCD" else number - 232
                    if mapping[f"{chain}:{number}"] != f"{chain}:{local}":
                        raise ValueError(f"Unexpected biological map: {map_path}")
            inputs[str(path)] = digest(path)
            inputs[str(map_path)] = digest(map_path)
            mobile = read_protein(path, mature_local=False)
            for parent, reference in refs.items():
                prefix = {
                    "model": model,
                    "state": state,
                    "parent": parent,
                    "is_source_parent": source_parent[variant] == parent,
                }
                result = compare(mobile, reference)
                records.append({**prefix, **result})
                summary.append(
                    {
                        **prefix,
                        "tetramer_backbone_rmsd_A": result[
                            "fixed_pairing_tetramer_backbone_rmsd_A"
                        ],
                        "best_permuted_rmsd_A": result["best_pair_permutation"][
                            "tetramer_backbone_rmsd_A"
                        ],
                        "best_permutation": result["best_pair_permutation"][
                            "reference_ABCD_to_mobile"
                        ],
                    }
                )
                for site in result["catalytic_sites"]:
                    common = {**prefix, "site": site["site"]}
                    site_rows.append(
                        {
                            **common,
                            **{
                                k: site[k]
                                for k in [
                                    "named_after_backbone_fit_A",
                                    "symmetry_after_backbone_fit_A",
                                    "independent_site_fit_A",
                                ]
                            },
                            "symmetry_after_protomer_backbone_fit_A": site[
                                "after_independent_protomer_backbone_fit"
                            ]["symmetry_after_backbone_fit_A"],
                        }
                    )
                    residue_rows.extend({**common, **row} for row in site["residues"])
                    atom_rows.extend({**common, **row} for row in site["atoms"])
    report = {
        "observed_utc": datetime.now(timezone.utc).isoformat(),
        "process_state": "completed",
        "scientific_acceptance": {
            "exact_required_atoms_present": True,
            "proper_rotations_only": True,
            "activity_or_TS_compatibility_established": False,
        },
        "method": {
            "length_unit": "angstrom",
            "numpy_version": np.__version__,
            "primary_pairing": "fixed A-E/B-F/C-G/D-H canonical pairing",
            "sensitivity": "all 24 simultaneous physical-protomer permutations; primary values unchanged",
            "fit": "unweighted N,CA,C,O; all 1312 residues, no sequence-identity filter",
            "catalytic_core": [113, 156, 186, 233, 272, 274],
            "symmetry": "enumerate Phe113 CD/CE ring pair swap and each Asp272/274 OD1/OD2 swap; no Asn O/N swap",
            "chemistry": "protein only; TS ligand and ES ligand never compared",
        },
        "source_parent": source_parent,
        "input_sha256": inputs,
        "comparisons": records,
    }
    (output / "comparison.json").write_text(json.dumps(report, indent=2) + "\n")
    for name, rows in [
        ("summary", summary),
        ("catalytic_sites", site_rows),
        ("catalytic_residues", residue_rows),
        ("catalytic_atoms", atom_rows),
    ]:
        write_csv(output / f"{name}.csv", rows)
    logging.info("Completed %d mapped protein comparisons", len(records))
    return report


def main() -> None:
    """Parse explicit immutable inputs and run the audit."""
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--manifest", type=Path, required=True)
    parser.add_argument("--inspection", type=Path, required=True)
    parser.add_argument("--output", type=Path, required=True)
    parser.add_argument("--source-parents", type=Path, required=True)
    parser.add_argument("--expected-models", type=int, required=True)
    args = parser.parse_args()
    run(
        args.manifest,
        args.inspection,
        args.output,
        args.source_parents,
        args.expected_models,
    )


if __name__ == "__main__":
    logging.basicConfig(level=logging.INFO)
    main()
