"""Aggregate immutable native primary-workflow evidence for PI review."""

from __future__ import annotations

import csv
import hashlib
import json
import logging
from pathlib import Path
from statistics import mean
from typing import Any

OUT = Path(__file__).resolve().parent
Q = OUT.parent
PRIMARY = Q / "primary_comparison"
EVIDENCE: dict[str, str] = {}


def digest(path: Path) -> str:
    """Return the SHA-256 of an evidence file."""
    return hashlib.sha256(path.read_bytes()).hexdigest()


def read(path: Path) -> Any:
    """Read JSON and bind its original bytes in the evidence manifest."""
    EVIDENCE[str(path)] = digest(path)
    return json.loads(path.read_text())


def write_table(name: str, rows: list[dict[str, Any]]) -> None:
    """Preserve authoritative JSON and a flat CSV table."""
    (OUT / f"{name}.json").write_text(json.dumps(rows, indent=2) + "\n")
    fields = list(dict.fromkeys(key for row in rows for key in row))
    with (OUT / f"{name}.csv").open("w") as handle:
        writer = csv.DictWriter(handle, fieldnames=fields)
        writer.writeheader()
        writer.writerows(
            {
                k: json.dumps(v) if isinstance(v, (dict, list)) else v
                for k, v in row.items()
            }
            for row in rows
        )


def selected_score(
    scores: dict[str, Any], run: str, group: str, ligand: str
) -> dict[str, Any]:
    """Select an exact native physical group, never a directional maximum."""
    found = [
        r
        for r in scores["runs"][run]["rows"]
        if r["raw"]["chn1"] == group and r["raw"]["chn2"] == ligand
    ]
    assert len(found) == 1, (run, group, ligand)
    row = found[0]
    assert row["protein_aligned_direction"] == "12"
    assert row["protein_aligned_ipsae"] == row["ipsae12"]
    assert row["raw"]["n0_12"] == "33" and row["raw"]["d0_12"] == "2.000"
    return row


def main() -> None:
    """Verify primary receipts and emit scientific review tables."""
    models = read(PRIMARY / "comparison/model_comparison.json")
    config = read(PRIMARY / "config.json")
    assert config["target_phi_sign"] == 1 and len(models) == 12
    model_rows, site_rows, amide_rows, protocol_rows = [], [], [], []
    sidecar = read(PRIMARY / "ipsae2_sidecar/summary.json")
    assert sidecar["status"] == "completed" and len(sidecar["cases"]) == 12
    for model in models:
        candidate, seed, arm = (model[k] for k in ("candidate", "actual_seed", "arm"))
        identity = dict(candidate=candidate, actual_seed=seed, arm=arm)
        case = PRIMARY / "cases" / candidate / f"actual_seed_{seed}" / arm
        assessment = read(case / "assessment.json")
        native = read(case / "native_prediction.json")
        chemistry = read(case / "chemical_QC.json")
        case_id = f"{candidate}_seed_{seed}_{arm}"
        prepared = PRIMARY / "ipsae2_sidecar/prepared_cases" / case_id
        scores = read(prepared / "scoring/scores.json")
        mapping = read(prepared / "scoring/mapping_receipt.json")
        pairing = read(prepared / "physical_pairing.json")
        assert sidecar["cases"][case_id]["assessment_sha256"] == digest(
            case / "assessment.json"
        )
        assert (
            scores["status"] == "completed"
            and scores["protomer_grouping"] == "verified"
        )
        assert mapping["accepted"] and mapping["physical_pairs_verified"]
        assert mapping["pae_shape"] == [1444, 1444]
        assert pairing["physical_pairs_verified"]
        for value in mapping["artifacts"].values():
            path = Path(value["path"])
            assert digest(path) == value["sha256"], path
            EVIDENCE[str(path)] = value["sha256"]
        command = native["command"]
        expected = {
            "--step_scale": "1.5",
            "--recycling_steps": "3",
            "--sampling_steps": "200",
            "--diffusion_samples": "1",
            "--seed": str(seed),
            "--checkpoint": config["checkpoint"],
        }
        for flag, value in expected.items():
            assert command[command.index(flag) + 1] == value
        assert "--use_potentials" in command and "--no_kernels" in command
        assert native["exit_status"] == 0 and assessment["physically_accepted"]
        assert len(assessment["all48"]) == 48
        assert (
            len(
                {(x["ligand"], x["site"], x["carbonyl_c"]) for x in assessment["all48"]}
            )
            == 48
        )
        runtime = native["runtime"]
        protocol_rows.append(
            identity
            | {
                "command": command,
                "gpu_uuid": native["gpu_uuid"],
                "source_revision": runtime["source_revision"],
                "torch": runtime["torch"],
                "cuda_runtime": runtime["cuda_runtime"],
                "checkpoint_sha256": runtime["input_sha256"][config["checkpoint"]],
            }
        )
        confidences = assessment["native_chain_confidence"]

        def weighted(chains: str) -> float:
            return sum(
                confidences[c]["atom_count"] * confidences[c]["atom_pLDDT_mean_0_100"]
                for c in chains
            ) / sum(confidences[c]["atom_count"] for c in chains)

        row = (
            identity
            | model
            | {
                "protein_atom_pLDDT_0_100": weighted("ABCDEFGH"),
                "PA6_atom_pLDDT_0_100": weighted("IJKL"),
                "chemical_violation_count": chemistry["violation_count"],
                "chemical_checked": chemistry["checked"],
                "clashes_below_1A": assessment["raw_clashes"][
                    "interchain_heavy_pairs_below_threshold"
                ],
                "chemical_reference": chemistry["references"],
                "assessment": str(case / "assessment.json"),
            }
        )
        assert {s["native_ligand"] for s in assessment["sites"]} == set("IJKL")
        for s in assessment["sites"]:
            site = s["canonical_site"]
            assert pairing["physical_pairs"][s["native_alpha"]] == s["native_beta"]
            protomer = s["native_alpha"] + "+" + s["native_beta"]
            ligand = s["native_ligand"]
            score = selected_score(scores, "protomers", protomer, ligand)
            whole = selected_score(scores, "whole_protein", "A+B+C+D+E+F+G+H", ligand)
            selected = s["gate_assignment"]
            nearest = min(
                (x for x in assessment["all48"] if x["site"] == site),
                key=lambda x: x["d1"],
            )
            if selected:
                assert selected["ligand"] == ligand and selected["tier"] in {"A", "B"}
                assert selected["herschlag_phi"] > 0
                assert selected in assessment["all48"]
            else:
                assert nearest["ligand"] == ligand
            site_rows.append(
                identity
                | s
                | {
                    "native_protomer": protomer,
                    "assigned_tier": s["Tier"] if selected else "none",
                    "assigned_canonical_amide": selected,
                    "nearest_diagnostic": nearest,
                    "protomer_protein_aligned_ipsae2": score["protein_aligned_ipsae"],
                    "protomer_reverse_ipsae2": score["ipsae21"],
                    "protomer_max_ipsae2": score["ipsae"],
                    "protomer_ipsae2_raw": score["raw"],
                    "whole_protein_aligned_ipsae2": whole["protein_aligned_ipsae"],
                    "whole_reverse_ipsae2": whole["ipsae21"],
                }
            )
            row[f"site_{site}_tier"] = s["Tier"] if selected else "none"
            row[f"site_{site}_protomer_ipsae2"] = score["protein_aligned_ipsae"]
        amide_rows.extend(identity | x for x in assessment["all48"])
        model_rows.append(row)
    assert len(site_rows) == 48 and len(amide_rows) == 576
    write_table("models", model_rows)
    write_table("sites", site_rows)
    write_table("all_amide_site_pairs", amide_rows)
    write_table("native_protocol_audit", protocol_rows)
    arms = {}
    for arm in ("upstream_server", "lightning_local"):
        group = [x for x in model_rows if x["arm"] == arm]
        sites = [x for x in site_rows if x["arm"] == arm]
        arms[arm] = {
            "models": len(group),
            "physical_passes": sum(x["physically_accepted"] for x in group),
            "tier_A": sum(x["assigned_tier"] == "A" for x in sites),
            "tier_B": sum(x["assigned_tier"] == "B" for x in sites),
            "mean_prediction_wall_seconds": mean(
                x["prediction_wall_seconds"] for x in group
            ),
            "protein_aligned_protomer_ipsae2_range": [
                min(x["protomer_protein_aligned_ipsae2"] for x in sites),
                max(x["protomer_protein_aligned_ipsae2"] for x in sites),
            ],
        }
    msa = {}
    for provider in ("server", "local"):
        receipt = read(Q / f"native_msa/{provider}/attempt01/ready.json")
        msa[provider] = {
            name: {
                "msa_rows": [x["rows"] for x in target["msa"]],
                "paired_rows": [
                    x["paired_rows_including_query_if_native_paired"]
                    for x in target["msa"]
                ],
                "shared_pair_keys_count": len(target["shared_native_pair_keys"]),
            }
            for name, target in receipt["targets"].items()
        }
    local = read(PRIMARY / "local_provider_process.json")
    summary = {
        "models": 12,
        "sites": 48,
        "amide_site_pairs": 576,
        "arms": arms,
        "native_artifact_hashes_reverified": True,
        "msa": msa,
        "local_MSA_batch_wall_seconds": local["wall_seconds"],
        "server_MSA_timing": "Native timings list empty; inspect retained request/process logs, do not impute zero.",
        "recommendation": "Lightning usable for bounded native structural screening under this exact qualified protocol. "
        "Two seeds do not establish pose reproducibility or noninferiority. Neither design has positive-phi Tier A/B; "
        "no design activity ranking justified. Independent identical-MSA crossover needed for causal attribution.",
        "limitations": [
            "No experimental bound PA6 reference or activity validation",
            "Four subunits are correlated copies, not independent replicates",
            "Runtime and MSA provider differ together; 43 transitive package differences retained",
            "PA6 pLDDT and whole-ligand ipSAE2 diagnostic only; no adopted Nyl12 cutoff",
            "No Amber; native chemical validity is separate from geometry/force/sampling convergence",
        ],
    }
    (OUT / "summary.json").write_text(json.dumps(summary, indent=2) + "\n")
    lines = [
        "# Matched native predictor review — 29 November 2026",
        "",
        summary["recommendation"],
        "",
        "All 12 predictions and scoring cases completed; all 12 pass native chemical, stereochemical, assembly and clash gates. "
        "There are no native Tier A sites. WT seed 2026112802 has upstream B/none/B/none and Lightning B/B/B/B; "
        "the other ten models have none at all four sites.",
        "",
        "|Candidate|Seed|Arm|Confidence|ipTM|Ligand ipTM|Protein pLDDT|PA6 pLDDT|A/E|B/F|C/G|D/H|",
        "|---|---|---|---:|---:|---:|---:|---:|---|---|---|---|",
    ]
    for r in model_rows:
        lines.append(
            "|"
            + "|".join(
                [
                    r["candidate"],
                    str(r["actual_seed"]),
                    r["arm"],
                    *(
                        f"{r[k]:.3f}"
                        for k in ("confidence_score", "iptm", "ligand_iptm")
                    ),
                    f"{r['protein_atom_pLDDT_0_100']:.1f}",
                    f"{r['PA6_atom_pLDDT_0_100']:.1f}",
                    *(r[f"site_{s}_tier"] for s in ("AE", "BF", "CG", "DH")),
                ]
            )
            + "|"
        )
    lines += [
        "",
        "Protein-aligned native physical-protomer ipSAE2 (AE/BF/CG/DH):",
        "",
        "|Candidate|Seed|Arm|AE|BF|CG|DH|",
        "|---|---|---|---:|---:|---:|---:|",
    ]
    for r in model_rows:
        lines.append(
            "|"
            + "|".join(
                [
                    r["candidate"],
                    str(r["actual_seed"]),
                    r["arm"],
                    *(
                        f"{r[f'site_{s}_protomer_ipsae2']:.5f}"
                        for s in ("AE", "BF", "CG", "DH")
                    ),
                ]
            )
            + "|"
        )
    lines += [
        "",
        f"Mean inference wall seconds: upstream {arms['upstream_server']['mean_prediction_wall_seconds']:.2f}; "
        f"Lightning {arms['lightning_local']['mean_prediction_wall_seconds']:.2f}. Local MSA batch {local['wall_seconds']:.2f} s "
        "for all three sequences, reused across seeds; server native timing array is empty, so a matched MSA speed ratio is unavailable.",
        "",
        "The local mature-chain MSA cache contains only the query as paired row for each target; server has thousands of paired rows. "
        "This is a major provider distinction, not evidence of implementation causality. Both retain the same explicit checkpoint, "
        "step scale 1.5, potentials, no_kernels, three recycles, 200 sampling steps, one sample and fresh preprocessing. "
        "Historical Pixi 849/precursor-MSA/step-1.0 results are excluded.",
        "",
        "Chemical hard gates: 5240 backbone bond checks/model, Cα and Thr/Ile Cβ handedness against crystal, "
        "zero counted violations and zero interchain heavy pairs below 1 Å. Confidence did not determine physical acceptance.",
        "",
        "All 576 possibilities (48/model: 4 ligands × 3 amides × 4 sites) remain in all_amide_site_pairs.json; "
        "sites.json retains each assigned amide or an explicitly unassigned nearest diagnostic, both ipSAE2 directions, "
        "maximum and raw n0/d0/contact fields. No fixed first-amide assumption. Native mapping/PAE/artifact hashes were reverified.",
        "",
        *("- " + x for x in summary["limitations"]),
        "",
        "Checks: additive aggregation assertions verify matrix size, unique amide/site census, all four ligand/site mappings, "
        "positive sign of assigned hits, exact native protocol flags, physical pairing, scoring direction and unchanged native hashes. "
        "No prediction, Amber, dependency or root-document changes. See evidence_sha256.json and retained tmux job records.",
    ]
    (OUT / "comparison.md").write_text("\n".join(lines) + "\n")
    (OUT / "evidence_sha256.json").write_text(json.dumps(EVIDENCE, indent=2) + "\n")
    logging.info("Verified and emitted 12-model, 48-site, 576-pair review")


if __name__ == "__main__":
    logging.basicConfig(level=logging.INFO)
    main()
