"""Produce a private source-hashed paired ranking from existing qualified evidence."""

from __future__ import annotations

import csv
import hashlib
import json
import logging
from collections import Counter, defaultdict
from pathlib import Path

from adapter import Inputs, ROOT, SEEDS, sha
from native_evidence import collect_native
from nyl12_covalent.sequence_ranking import build_ranking, counts
from nyl12_covalent.sequence_ranking_selection import diverse_order, qualify_pool

OUT = Path(__file__).resolve().parent
SNAP = ROOT / "analysis/nyl12_design_inspection/snapshots/20261202T040932974751Z"


def write_csv(name: str, rows: list[dict]) -> None:
    """Write explicit nulls and stable union columns."""
    keys = list(dict.fromkeys(k for row in rows for k in row))
    with (OUT / name).open("w") as handle:
        writer = csv.DictWriter(handle, fieldnames=keys)
        writer.writeheader()
        writer.writerows(
            {
                k: "null"
                if row.get(k) is None
                else json.dumps(row[k])
                if isinstance(row[k], (dict, list))
                else row[k]
                for k in keys
            }
            for row in rows
        )


def main() -> None:
    """Join source-pinned observations, qualify sequences, and publish triage."""
    inputs = Inputs()
    inputs.collect(SNAP)
    merged, rmsds = inputs.merged()
    result = build_ranking(merged, SEEDS, rmsds)
    assert "negative_catalytic_RMSD" in result["objectives_maximize"]
    tail_result = {
        "ranked": [r for r in result["ranked"] if r["candidate"].startswith("tail_")],
        "rejections": [
            r for r in result["rejections"] if r["candidate"].startswith("tail_")
        ],
        "limitations": [],
    }
    tail_proof = qualify_pool(
        tail_result,
        ROOT
        / "design/nyl12_tail_pilot_20261129/generation_run01/deduplicated_pool.json",
        ROOT / "design/nyl12_tail_pilot_20261129/generation_preparation/manifest.json",
    )
    inputs.hashes.update(tail_proof["source_sha256"])
    result["tail_sequence_qualification"] = tail_proof
    allrows = result["ranked"] + result["rejections"] + result["WT_benchmark"]
    bycandidate = defaultdict(list)
    for c in result["cases"]:
        bycandidate[c["candidate"]].append(c)
    sequences, identities = {}, {}
    base = (
        ROOT
        / "design/nyl12_relay_ts_ensemble_20261126/full_variability_expansion_20261130"
    )
    receipt_dirs = {
        "continued_": ROOT
        / "design/nyl12_balanced_continuation96_20261202/generation/candidate_receipts",
        "tail_": ROOT
        / "design/nyl12_tail_pilot_20261129/generation_run01/candidate_receipts",
        "balanced_": ROOT
        / "design/nyl12_balanced_expansion_20261201/generation/candidate_receipts",
        "fullctl_": base / "control_generation_run01/candidate_receipts",
        "full_": base / "core314_comparison/generation_run01/candidate_receipts",
    }
    for row in allrows:
        candidate = row["candidate"]
        group = sorted(bycandidate[candidate], key=lambda c: c["seed"])
        attrs = [
            inputs.attributes[f"{candidate}_seed_{seed}"]
            for seed in SEEDS
            if f"{candidate}_seed_{seed}" in inputs.attributes
        ]
        row["missing_seed_sequence_metadata"] = [
            seed
            for seed in SEEDS
            if f"{candidate}_seed_{seed}" not in inputs.attributes
        ]
        seqs = [a["alpha_sequence"] + a["beta_sequence"] for a in attrs]
        assert len(set(seqs)) == 1 and len(seqs[0]) == 328
        sequences[candidate] = seqs[0]
        digest = hashlib.sha256(seqs[0].encode()).hexdigest()
        row["sequence_sha256"] = digest
        if candidate != "WT" and not candidate.startswith("tail_"):
            receipt = next(
                directory / f"{candidate}.json"
                for prefix, directory in receipt_dirs.items()
                if candidate.startswith(prefix)
            )
            proof = inputs.load(receipt)
            assert proof["accepted"] is True
            assert (
                proof["alpha_sequence_sha256"]
                == hashlib.sha256(attrs[0]["alpha_sequence"].encode()).hexdigest()
            )
            assert (
                proof["beta_sequence_sha256"]
                == hashlib.sha256(attrs[0]["beta_sequence"].encode()).hexdigest()
            )
            row["protection_status"] = (
                "passed_existing_full_profile_and_four_copy_tie_receipt"
            )
            row["generation_receipt"] = str(receipt)
            row["actual_substitutions"] = attrs[0]["mutation_count"]
            row["mutable_positions"] = attrs[0]["mask_count"]
            row["profile_ids"] = attrs[0]["profile_ids"]
            if digest in identities:
                raise ValueError(
                    f"Duplicate sequence identities require explicit collapse: {candidate}, {identities[digest]}"
                )
            identities[digest] = candidate
        if candidate != "WT":
            row["actual_substitutions"] = attrs[0]["mutation_count"]
            row["mutable_positions"] = attrs[0]["mask_count"]
            if digest in identities and identities[digest] != candidate:
                raise ValueError("Duplicate design precursor")
            identities[digest] = candidate
        row["seed_states"] = {c["seed"]: c["state"] for c in group}
        row["A_by_seed"] = {
            c["seed"]: counts(c, "Amber_relaxed", ("A",)) for c in group
        }
        row["AB_by_seed"] = {
            c["seed"]: counts(c, "Amber_relaxed", ("A", "B")) for c in group
        }
        row["maturation_status"] = (
            "unmeasured_precursor_processing_requires_experimental_check"
        )
        row["maturation_region_actual_changes"] = [
            p
            for p in range(221, 236)
            if seqs[0][p - 1] != sequences.get("WT", seqs[0])[p - 1]
        ]
    wtseq = sequences["WT"]
    for row in allrows:
        seq = sequences[row["candidate"]]
        row["maturation_region_actual_changes"] = [
            p for p in range(221, 236) if seq[p - 1] != wtseq[p - 1]
        ]
        assert row["actual_substitutions"] == sum(
            a != b for a, b in zip(seq, wtseq, strict=True)
        )
    wtids = defaultdict(set)
    for row in inputs.wt:
        wtids[row["case"]].add(row["native_cif_sha256"])
    assert all(len(v) == 1 for v in wtids.values()) and len(wtids) == 2
    ordered = diverse_order(result["ranked"], sequences)
    result.update(
        pinned_snapshot=str(SNAP),
        input_observation_utc=SNAP.name,
        pending_sources=inputs.pending,
        source_report_failures=inputs.failures,
        WT_cache_audit=inputs.wt,
        sequence_deduplication="all_design_precursors_unique; cached_WT_deduplicated_to_two_independent_seeds",
        panels={str(size): ordered[:size] for size in (12, 24, 48)},
        decision={
            "matched_MD": "explicitly_deferred_until_more_quality_candidates",
            "redesign_and_US": "continue_existing_authorized_workflows",
            "experimental_claim": "provisional_structural_hypotheses_no_activity_improvement_claim",
        },
    )
    result["limitations"] = [
        x
        for x in result["limitations"]
        if not x.startswith("Protection evidence absent")
    ]
    result["counts"] = dict(
        total_design_sequences=len(allrows) - 1,
        ranked_pose_recovered=len(result["ranked"]),
        incomplete_or_rejected=len(result["rejections"]),
        complete_paired_designs=sum(
            r["state"] == "complete" for r in allrows if r["candidate"] != "WT"
        ),
        paired_ge3A=sum(
            r["worst_seed_A"] is not None and r["worst_seed_A"] >= 3
            for r in result["ranked"]
        ),
        paired_ge3AB=sum(r["distributed_pose_support"] for r in result["ranked"]),
    )
    result["state_counts"] = dict(
        Counter(r["state"] for r in allrows if r["candidate"] != "WT")
    )
    native_evidence = collect_native(
        inputs, {r["candidate"] for r in result["ranked"]} | {"WT"}
    )
    result["native_evidence"] = native_evidence
    for name, rows in native_evidence.items():
        write_csv(name + ".csv", rows)
    result["source_sha256"] = inputs.hashes
    for p in [
        *OUT.glob("*.py"),
        *Path(__file__).with_name("nyl12_covalent").glob("sequence_ranking*.py"),
    ]:
        result["source_sha256"][str(p)] = sha(p)
    result["limitations"].extend(
        [
            "Native confidence belongs to native coordinates; no reassignment to Amber.",
            "Both 2+2 and 3+1 hypothetical amide products remain eligible; target_phi_sign=+1.",
            "Pure alpha-alpha scores remain separate from combined protomer interfaces.",
            "All four nested sites retained; no forced panel filling.",
        ]
    )
    (OUT / "ranking_authoritative.json").write_text(
        json.dumps(result, indent=2, allow_nan=False) + "\n"
    )
    write_csv("shortlist.csv", result["ranked"])
    write_csv("all_sequence_status.csv", allrows)
    write_csv(
        "paired_cases.csv",
        [{k: v for k, v in c.items() if k != "sites"} for c in result["cases"]],
    )
    write_csv(
        "site_details.csv",
        [
            {"candidate": c["candidate"], "seed": c["seed"], **s}
            for c in result["cases"]
            for s in c["sites"]
        ],
    )
    write_csv("provisional_diverse_panel.csv", ordered)
    lines = [
        "# Paired-seed structural prioritization",
        "",
        f"Observed snapshot `{SNAP.name}`. " + json.dumps(result["counts"]),
        "",
        "Matched MD is explicitly deferred until more quality candidates are available. Existing redesign and US continue. These are future experimental hypotheses; expression, solubility, precursor maturation, and hydrolysis/product assays remain required.",
        "",
        "|Alias|Front|A seed03/04|AB seed03/04|Worst catalytic RMSD Å|Worst contact5 ipSAE2|Worst native protein ipTM|",
        "|---|---:|---|---|---:|---:|---:|",
    ]
    for row in result["ranked"] + result["WT_benchmark"]:
        lines.append(
            f"|{row['alias']}|{row['pareto_front']}|{'/'.join(str(v) for v in row['A_by_seed'].values())}|{'/'.join(str(v) for v in row['AB_by_seed'].values())}|{row['catalytic_RMSD']}|{row['contact5_worst_seed_mean']}|{row['protein_iptm_worst_seed']}|"
        )
    lines.extend(
        [
            "",
            "Pareto fronts reuse the unchanged qualified algorithm and five objectives, without weights or ligand pLDDT cutoffs. Farthest-first exact precursor Hamming diversity respects fronts. WT is separate; identical cached WT files across cohorts do not add independent replicates. Missing/rejected companions remain explicit null/status evidence in all_sequence_status.csv.",
            "",
            "Native contact5 direction12 is whole protein-contact-chain-union aligned to whole ligand. Direction21 and pure alpha-alpha versus combined-protomer interface statistics are separate namespaces; these never substitute for the ranking objective. Confidence and post-Amber geometry refer to different stages. Both 2+2 and 3+1 are eligible; no product/activity outcome is inferred.",
            "",
            "Protection and mutation counts use accepted existing candidate receipts and exact precursor comparisons; mask permissions do not imply mutation. Mature-chain models do not validate maturation.",
            "",
            "Reproduce this frozen cycle using its command.json and pinned_inputs.json; runtime and full source closure are recorded in closure.json.",
            "",
            "Private ignored report; never commit precursor evidence. All input/source identities are in ranking_authoritative.json.",
        ]
    )
    cohort_counts = defaultdict(Counter)
    for row in result["ranked"] + result["rejections"]:
        cohort = (
            "tail48"
            if row["candidate"].startswith("tail_")
            else "continued96"
            if row["candidate"].startswith("continued_")
            else "balanced144"
            if row["candidate"].startswith("balanced_")
            else "core16"
            if row["candidate"].startswith("full_")
            else "fullctl8"
        )
        cohort_counts[cohort][row["state"]] += 1
        cohort_counts[cohort]["pose_recovered"] += int(
            row["pose_recovered"] and row["state"] == "complete"
        )
    lines.extend(
        [
            "",
            "Sequence states: " + json.dumps(result["state_counts"]),
            "",
            "|Cohort|Complete paired|Pending|Failed|Paired pose recovered|",
            "|---|---:|---:|---:|---:|",
        ]
    )
    lines.extend(
        f"|{k}|{v['complete']}|{v['pending']}|{v['failed']}|{v['pose_recovered']}|"
        for k, v in cohort_counts.items()
    )
    lines.extend(
        [
            "",
            f"Distributed-pose designs (at least three A/B per seed): {result['counts']['paired_ge3AB']}; designs with at least three A per seed: {result['counts']['paired_ge3A']}. Broad pose-recovery designs: {len(result['ranked'])}. Pareto-front-one tradeoffs: {sum(r['pareto_front'] == 1 for r in result['ranked'])}. Panels are provisional structural hypotheses with explicit shortfalls; no activity improvement or precursor maturation is established. Matched MD remains deferred.",
        ]
    )
    (OUT / "report.md").write_text("\n".join(lines) + "\n")
    logging.info("Ranking complete: %s", result["counts"])


if __name__ == "__main__":
    logging.basicConfig(level=logging.INFO)
    main()
