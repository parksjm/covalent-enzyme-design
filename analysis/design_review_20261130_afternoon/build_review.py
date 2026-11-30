"""Extract sequence-free design review from existing qualified receipts."""

from __future__ import annotations

import csv
import hashlib
import json
from collections import Counter, defaultdict
from datetime import datetime, timezone
from pathlib import Path
from statistics import mean

ROOT = Path("/data/jpc/covalent-enzyme-design")
OUT = Path(__file__).resolve().parent
OLD = ROOT / "design/nyl12_tail_pilot_20261129/downstream"
NEW = (
    ROOT / "design/nyl12_relay_ts_ensemble_20261126/full_variability_expansion_20261130"
)
SOURCES: dict[str, str] = {}


def read(path: Path) -> dict:
    """Read and hash an existing JSON evidence artifact."""
    raw = path.read_bytes()
    SOURCES[str(path)] = hashlib.sha256(raw).hexdigest()
    return json.loads(raw)


def write_table(name: str, rows: list[dict]) -> None:
    """Write one nonempty numerical table."""
    assert rows
    with (OUT / name).open("w") as handle:
        writer = csv.DictWriter(handle, fieldnames=list(rows[0]))
        writer.writeheader()
        writer.writerows(rows)


def main() -> None:
    """Publish bounded current status and qualified numerical comparisons."""
    observed = datetime.now(timezone.utc).isoformat()
    state = read(OLD / "release05/state/state.json")
    cases = []
    assigned = []
    for case, stages in state["cases"].items():
        if stages.get("endpoint_qc", {}).get("status") != "completed":
            continue
        receipt = read(Path(stages["endpoint_qc"]["receipt"]))
        assert all(
            receipt[k]
            for k in [
                "native_accepted",
                "force_converged",
                "chemical_after_accepted",
                "endpoint_assembly_accepted",
            ]
        )
        snap = receipt["postprocess"]["snapshots"]
        assert snap["after"]["target_phi_sign"] == 1
        candidate, seed = case.rsplit("_seed_", 1)
        cases.append(
            {
                "case": case,
                "candidate": candidate,
                "seed": int(seed),
                "before_AB_sites": snap["before"]["assigned_ab_count"],
                "after_AB_sites": snap["after"]["assigned_ab_count"],
                "force_RMS": receipt["relaxation"]["final_rms_gradient"],
            }
        )
        for site, row in zip(
            snap["after"]["assigned_site_order"], snap["after"]["assigned"], strict=True
        ):
            item = {"case": case, "site": site, "AB_assigned": row is not None}
            for key in [
                "ligand",
                "carbonyl_c",
                "carbonyl_o",
                "leaving_n",
                "d1",
                "d2",
                "d3",
                "a_bd",
                "herschlag_phi",
            ]:
                item[key] = row.get(key) if row is not None else None
            assigned.append(item)
    by_candidate = defaultdict(list)
    for row in cases:
        by_candidate[row["candidate"]].append(row)
    ranking = [
        {
            "candidate": candidate,
            "accepted_seeds": len(rows),
            "minimum_AB_sites": min(r["after_AB_sites"] for r in rows),
            "total_AB_sites": sum(r["after_AB_sites"] for r in rows),
            "seed_AB_counts": "|".join(str(r["after_AB_sites"]) for r in rows),
        }
        for candidate, rows in by_candidate.items()
    ]
    ranking.sort(
        key=lambda r: (
            -int(r["accepted_seeds"] == 2),
            -r["minimum_AB_sites"],
            -r["total_AB_sites"],
            r["candidate"],
        )
    )
    selected = {"WT", "tail_11", "tail_28", "tail_43", "tail_44"}
    rmsd_path = OUT / "best10/metrics/all_parent_RMSD/summary.csv"
    SOURCES[str(rmsd_path)] = hashlib.sha256(rmsd_path.read_bytes()).hexdigest()
    rmsd = [
        r
        for r in csv.DictReader(rmsd_path.open())
        if r["model"].rsplit("_seed_", 1)[0] in selected
    ]
    confidence = read(OUT / "best10/native_confidence/native_protein_confidence.json")
    conf = [r for r in confidence["aggregates"] if r["candidate"] in selected]
    conf = [{k: v for k, v in row.items()} for row in conf]
    control = read(NEW / "downstream/release02/state/state.json")
    core = read(NEW / "core314_comparison/queue_run01/state.json")
    core_queue = read(NEW / "core314_comparison/downstream/queue_state.json")
    canary = NEW / "core314_comparison/upstream/cases/full_01_seed_2026113003"
    chemical = read(canary / "chemical_QC.json")
    prediction = read(canary / "native_prediction.json")
    dispatch = read(canary / "dispatch.process.json")
    canary_control = read(NEW / "downstream/canary01/comparison_acceptance.json")
    summary = {
        "observed_utc": observed,
        "old_controller_process_completed": state["process_completed"],
        "old_controller_state": state["status"],
        "accepted_endpoint_cases": len(cases),
        "amber_counts": dict(
            Counter(
                s.get("amber", {}).get("status", "absent")
                for s in state["cases"].values()
            )
        ),
        "ranking": ranking,
        "control_state": control["status"],
        "control_case_count": len(control["cases"]),
        "core_upstream": core,
        "core_downstream": core_queue,
        "core_failure": {
            "candidate": "full_01",
            "seed": 2026113003,
            "prediction_exit": prediction["exit_status"],
            "dispatch_exit": dispatch["exit_status"],
            "physical_QC_accepted": chemical["accepted"],
            "bounds": chemical["bounds"],
            "violations": chemical["violations"],
            "source_CIF_sha256": chemical["input_sha256"],
        },
        "control_canary_acceptance": canary_control,
        "source_sha256": SOURCES,
        "claims_improved_activity": False,
        "limitations": [
            "Best10 RMSD/protein confidence computed with existing frozen reporters; current endpoint counts use current receipts.",
            "Only WT, tail11/28/43/44 have the new complete matched structural/interface comparison here.",
            "Interprotomer labels/directions permutation-sensitive; ipTM means summarize original chain-pair components.",
            "Only qualified AB assignments populated; blank sites are unassigned, not missing measurements.",
            "No sequence, mutation list, raw structure or new molecular simulation published.",
        ],
    }
    write_table("accepted_cases.csv", cases)
    write_table("assigned_positive_phi_sites.csv", assigned)
    write_table("candidate_ranking.csv", ranking)
    write_table("selected_all_parent_RMSD.csv", rmsd)
    write_table("selected_native_protein_confidence.csv", conf)
    (OUT / "summary.json").write_text(json.dumps(summary, indent=2) + "\n")
    lines = [
        f"Observed UTC: {observed}",
        "",
        f"Old51 controller remains {state['status']}; {len(cases)}/98 total endpoints accepted (39 originally adopted).",
        f"Control18: {control['status']}; completed control canary is available separately. Core314 upstream failed true native chemical QC; downstream waits.",
        "Core full_01/2026113003: predictor/dispatcher exit0; ASN A232 C–O 0.715113903 Å outside [0.8,2.0] Å. Raw output preserved; no retry or altered options.",
        "",
        "| Candidate | Accepted seeds | A/B sites across four sites, seed3003/3004 |",
        "| --- | ---: | --- |",
    ]
    for row in ranking[:5]:
        lines.append(
            f"| {row['candidate']} | {row['accepted_seeds']} | {row['seed_AB_counts'].replace('|', ', ')} |"
        )
    lines += [
        "",
        "Tables retain signed assigned-site distances/angles, all-parent native/Amber RMSD, four alpha/beta and six interprotomer native protein-only confidence with matched WT deltas.",
        "Best10 actual all-parent RMSD/native-interface reporting completed at 19:27:44 UTC with exit0 and all ten endpoints accepted. Native confidence is not post-Amber confidence. Interprotomer labels are permutation-sensitive. ipTM grouped values are constituent chain-pair means.",
        "Tail_11 and tail_28 match WT at four of four A/B sites in both seeds; this is a geometric tie, with no activity or affinity improvement claim. Tail changes also require experimental maturation checks.",
        "One CPU-only numerical report ran; no molecular simulation/prediction jobs launched, stopped or modified. No new sequence data exported. Sources and hashes are in summary.json.",
    ]
    lines += [
        "",
        "| Candidate | Alpha→beta ipSAE2 | Beta→alpha ipSAE2 | Intra ipTM 12/21 | Inter ipSAE2 12/21 |",
        "| --- | ---: | ---: | --- | --- |",
    ]
    for candidate in ["WT", "tail_11", "tail_28", "tail_43", "tail_44"]:
        aggregates = {
            r["interface_kind"]: r
            for r in conf
            if r["candidate"] == candidate
            and r["physical_interface"] == "ALL_INTERFACES_SAME_TYPE"
        }
        intra, inter = aggregates["intraprotomer"], aggregates["interprotomer"]
        lines.append(
            f"| {candidate} | {intra['ipsae2_12']:.4f} | {intra['ipsae2_21']:.4f} | {intra['chain_pair_ipTM_12_mean']:.4f}/{intra['chain_pair_ipTM_21_mean']:.4f} | {inter['ipsae2_12']:.4f}/{inter['ipsae2_21']:.4f} |"
        )
    lines += [
        "",
        "All three source-parent proper-rotation/permutation backbone RMSDs are retained in CSV. Below: mean over matched seeds to maximum_bin_primary_01 (Å).",
        "",
        "| Candidate | Native RMSD | Amber RMSD |",
        "| --- | ---: | ---: |",
    ]
    for candidate in ["WT", "tail_11", "tail_28", "tail_43", "tail_44"]:
        values = {
            stage: mean(
                float(r["best_permuted_rmsd_A"])
                for r in rmsd
                if r["model"].rsplit("_seed_", 1)[0] == candidate
                and r["parent"] == "maximum_bin_primary_01"
                and r["state"] == stage
            )
            for stage in ["native", "Amber"]
        }
        lines.append(
            f"| {candidate} | {values['native']:.3f} | {values['Amber']:.3f} |"
        )
    (OUT / "REVIEW.md").write_text("\n".join(lines) + "\n")


if __name__ == "__main__":
    main()
