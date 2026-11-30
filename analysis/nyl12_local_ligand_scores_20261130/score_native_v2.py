"""Bounded latest-source native PA6 confidence sidecar; no design launches."""

from __future__ import annotations

import argparse
import csv
import hashlib
import json
import logging
from pathlib import Path
from typing import Any

from ipsae.contacts import prepare_geometry
from ipsae.readers import load_model
from ipsae.scores import calculate_scores

from score_helpers import contacts, directions, parity

ROOT = Path(__file__).resolve().parents[2]
HERE = Path(__file__).resolve().parent
LOGGER = logging.getLogger(__name__)


def digest(path: Path) -> str:
    """Return SHA256 of a retained artifact."""
    return hashlib.sha256(path.read_bytes()).hexdigest()


def write_json(path: Path, value: Any) -> None:
    """Create finite evidence without replacing historical results."""
    with path.open("x") as handle:
        json.dump(value, handle, indent=2, allow_nan=False)
        handle.write("\n")


def write_csv(path: Path, rows: list[dict[str, Any]]) -> None:
    """Render a rectangular CSV view of authoritative JSON rows."""
    keys = list(dict.fromkeys(k for row in rows for k in row))
    with path.open("x") as handle:
        writer = csv.DictWriter(handle, keys)
        writer.writeheader()
        for row in rows:
            writer.writerow(
                {
                    k: json.dumps(v) if isinstance(v, (list, dict)) else v
                    for k, v in row.items()
                }
            )


def score_case(case: dict[str, Any], dest: Path) -> dict[str, Any]:
    """Validate native triplet, score groups and retain all alpha pairs."""
    name = case["case"]
    old_path = Path(case["ipsae2_scores"])
    receipt_path = old_path.parent / "mapping_receipt.json"
    receipt = json.loads(receipt_path.read_text())
    assert receipt["accepted"] is True
    artifacts = receipt["artifacts"]
    before = {k: digest(Path(v["path"])) for k, v in artifacts.items()}
    assert all(before[k] == v["sha256"] for k, v in artifacts.items())
    assert Path(artifacts["cif"]["path"]) == Path(case["native_cif"])
    inputs = [artifacts[k]["path"] for k in ("cif", "pae", "confidence")]
    data = load_model(inputs, verbose=False)
    geometry = prepare_geometry(data.atoms)
    proteins, ligands = receipt["protein_chains"], receipt["ligand_chains"]
    assert len(proteins) == 8 and len(ligands) == 4
    old = json.loads(old_path.read_text())
    official = calculate_scores(
        data.pae,
        data.tokens,
        geometry,
        native_df=data.native,
        all_pairs=True,
        protein_min_d0=1.0,
    )
    checked = parity(official, old["runs"]["chain_pairs"]["rows"])
    # Assignment is the accepted native geometry report, never the ligand letter alone.
    assignments = {ligand: [] for ligand in ligands}
    for site in case["sites"]:
        assignments[site["summary"]["ligand"]].append(site["summary"]["physical_site"])
    score_rows, contact_rows = [], []
    for ligand in ligands:
        base = {
            "case": name,
            "ligand_native": ligand,
            "physical_site_native": assignments[ligand][0]
            if len(assignments[ligand]) == 1
            else None,
            "physical_sites_native": assignments[ligand],
            "native_assignment_status": "unique_diagnostic_nearest_d1"
            if len(assignments[ligand]) == 1
            else "ambiguous_diagnostic_nearest_d1"
            if assignments[ligand]
            else "unassigned_diagnostic_nearest_d1",
            "coordinate_stage": "native",
            "native_cif_sha256": before["cif"],
            "native_pae_sha256": before["pae"],
        }
        touching = [dict(base, **contacts(geometry, p, ligand)) for p in proteins]
        contact_rows.extend(touching)
        pair = next(
            (
                [a, b]
                for a, b in case["physical_pairing"].items()
                if assignments[ligand] == [a + b]
            ),
            [],
        )
        groups = [
            ("contact5", [r["protein_chain"] for r in touching if r["contact_5A"]]),
            ("contact8", [r["protein_chain"] for r in touching if r["contact_8A"]]),
            ("all8", proteins),
            ("native_protomer", pair),
        ]
        groups.extend(
            ("native_pair_all", [a, b]) for a, b in case["physical_pairing"].items()
        )
        groups.extend(("individual", [p]) for p in proteins)
        for kind, members in groups:
            row = dict(
                base,
                group_kind=kind,
                protein_chains=members,
                **directions(data, members, ligand),
            )
            row["contact_status"] = (
                "contact_5A"
                if any(
                    r["contact_5A"] for r in touching if r["protein_chain"] in members
                )
                else "no_contact_5A"
            )
            row["minimum_heavy_distance_A"] = min(
                (
                    r["min_heavy_distance_A"]
                    for r in touching
                    if r["protein_chain"] in members
                ),
                default=None,
            )
            score_rows.append(row)
            if kind in ("all8", "native_protomer") and members:
                run = "whole_protein" if kind == "all8" else "protomers"
                matching = [
                    r["raw"]
                    for r in old["runs"][run]["rows"]
                    if r["raw"]["chn1"] == "+".join(members)
                    and r["raw"]["chn2"] == ligand
                ]
                assert len(matching) == 1
                for suffix in ("12", "21"):
                    assert (
                        abs(
                            row[f"score_{suffix}"]
                            - float(matching[0][f"ipsae{suffix}"])
                        )
                        < 5.1e-7
                    )
                    checked += 1
    alphas = set(case["physical_pairing"])
    alpha_rows = []
    for entry in old["runs"]["chain_pairs"]["rows"]:
        raw = entry["raw"]
        if raw["chn1"] in alphas and raw["chn2"] in alphas:
            alpha_rows.append(dict(case=name, coordinate_stage="native", **raw))
    assert len(alpha_rows) == 6
    assert before == {k: digest(Path(v["path"])) for k, v in artifacts.items()}
    tokens = data.tokens.to_dict("records")
    token_path = dest / f"{name}_tokens.csv"
    data.tokens.to_csv(token_path, index=False)
    return {
        "case": name,
        "ligand_scores": score_rows,
        "chain_contacts": contact_rows,
        "alpha_pairs": alpha_rows,
        "provenance": {
            "artifacts": artifacts,
            "mapping_receipt": str(receipt_path),
            "mapping_sha256": digest(receipt_path),
            "legacy_scores_sha256": digest(old_path),
            "legacy_directional_comparisons": checked,
            "native_artifacts_unchanged": True,
            "token_count": len(tokens),
            "token_map_sha256": digest(token_path),
            "tokenization_policy": data.token_policy,
        },
    }


def main() -> None:
    """Run the explicit native cases under a separate process record."""
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--metrics", type=Path, required=True)
    parser.add_argument("--output", type=Path, required=True)
    parser.add_argument("--cases", nargs="+")
    args = parser.parse_args()
    args.output.mkdir(exist_ok=False)
    payload = json.loads(args.metrics.read_text())
    cases = payload["native"]["cases"]
    if args.cases:
        cases = [c for c in cases if c["case"] in args.cases]
        assert len(cases) == len(args.cases)
    results = []
    for case in cases:
        result = score_case(case, args.output)
        write_json(args.output / f"{case['case']}.json", result)
        results.append(result)
        LOGGER.info("Accepted native scoring and parity: %s", case["case"])
    for key in ("ligand_scores", "chain_contacts", "alpha_pairs"):
        rows = [row for result in results for row in result[key]]
        write_json(args.output / f"{key}.json", rows)
        write_csv(args.output / f"{key}.csv", rows)
    write_json(
        args.output / "acceptance.json",
        {
            "software_acceptance": True,
            "cases": len(results),
            "native_only": True,
            "protein_min_d0_A": 1.0,
            "upstream_commit": "01b8a0e8d160e37de6b4d230a6b99c458ab26f59",
            "metrics_sha256": digest(args.metrics),
            "provenance": [r["provenance"] for r in results],
            "interpretation": "Confidence only; adaptive groups add alignment frames; no affinity/activity or catalytic claim",
        },
    )


if __name__ == "__main__":
    logging.basicConfig(level=logging.INFO)
    main()
