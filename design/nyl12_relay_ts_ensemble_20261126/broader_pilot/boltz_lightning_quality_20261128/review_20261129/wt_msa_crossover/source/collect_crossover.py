"""Compare WT missing cells to original same-provider baselines and await all four."""

from __future__ import annotations

import argparse
from datetime import datetime, timezone
import json
import logging
from pathlib import Path
import time
from typing import Any

from campaign_common import digest, journal, write
from nyl12_covalent.catalytic_alignment_geometry import wrapped_delta

OUT = Path(__file__).resolve().parents[1]
PRIMARY = OUT.parents[1] / "primary_comparison"
SEEDS = (2026112801, 2026112802)
CELLS = {
    "lightning_with_server_msa": "upstream_server",
    "upstream_with_local_msa": "lightning_local",
}
METRICS = ("d1", "d2", "d3", "a_bd", "herschlag_phi")


def read(path: Path) -> Any:
    """Read a retained evidence JSON document."""
    return json.loads(path.read_text())


def score(path: Path, site: dict[str, Any]) -> dict[str, Any]:
    """Select the native protein-aligned physical-protomer ligand score."""
    rows = read(path)["runs"]["protomers"]["rows"]
    group = site["native_alpha"] + "+" + site["native_beta"]
    matches = [
        r
        for r in rows
        if r["raw"]["chn1"] == group and r["raw"]["chn2"] == site["native_ligand"]
    ]
    assert len(matches) == 1 and matches[0]["protein_aligned_direction"] == "12"
    return matches[0]


def verify_case(case: Path, mapping: Path, hashes: dict[str, str]) -> dict[str, Any]:
    """Reverify unchanged native coordinate/PAE/confidence/structure bytes."""
    receipt = read(case / "native_prediction.json")
    assert receipt["status"] == "prediction_completed" and receipt["exit_status"] == 0
    mapping_record = read(mapping)
    assert mapping_record["accepted"] and mapping_record["physical_pairs_verified"]
    for artifact in mapping_record["artifacts"].values():
        path = Path(artifact["path"])
        assert digest(path) == artifact["sha256"], path
        hashes[str(path)] = artifact["sha256"]
    for name in ("assessment.json", "native_prediction.json"):
        path = case / name
        hashes[str(path)] = digest(path)
    return read(case / "assessment.json")


def delta(key: str, first: float, second: float) -> float:
    """Return crossover-minus-baseline geometry differences with wrapped phi."""
    return wrapped_delta(second, first) if key == "herschlag_phi" else second - first


def compare(label: str, seed: int, hashes: dict[str, str]) -> dict[str, Any]:
    """Compare one completed crossover against its original same-MSA cell."""
    baseline_arm = CELLS[label]
    newcase = OUT / "cases/WT" / f"actual_seed_{seed}" / label
    oldcase = PRIMARY / "cases/WT" / f"actual_seed_{seed}" / baseline_arm
    newscore = OUT / "scoring" / f"WT_seed_{seed}_{label}" / "scoring"
    oldscore = (
        PRIMARY
        / "ipsae2_sidecar/prepared_cases"
        / f"WT_seed_{seed}_{baseline_arm}"
        / "scoring"
    )
    new = verify_case(newcase, newscore / "mapping_receipt.json", hashes)
    old = verify_case(oldcase, oldscore / "mapping_receipt.json", hashes)

    def key(row: dict[str, Any]) -> tuple[str, ...]:
        return tuple(
            row[k] for k in ("site", "ligand", "carbonyl_c", "carbonyl_o", "leaving_n")
        )

    rows_old = {key(r): r for r in old["all48"]}
    rows_new = {key(r): r for r in new["all48"]}
    assert rows_old.keys() == rows_new.keys() and len(rows_old) == 48
    conf = {k: new["confidence"][k] - v for k, v in old["confidence"].items()}
    sites = []
    for oldsite, newsite in zip(old["sites"], new["sites"], strict=True):
        assert oldsite["canonical_site"] == newsite["canonical_site"]
        oldip, newip = (
            score(oldscore / "scores.json", oldsite),
            score(newscore / "scores.json", newsite),
        )
        sites.append(
            {
                "site": oldsite["canonical_site"],
                "native_protomer": [newsite["native_alpha"], newsite["native_beta"]],
                "native_ligand": newsite["native_ligand"],
                "baseline_tier": oldsite["Tier"],
                "crossover_tier": newsite["Tier"],
                "baseline_assigned_amide": oldsite["gate_assignment"],
                "crossover_assigned_amide": newsite["gate_assignment"],
                "baseline_protein_aligned_ipsae2": oldip["protein_aligned_ipsae"],
                "crossover_protein_aligned_ipsae2": newip["protein_aligned_ipsae"],
                "protein_aligned_ipsae2_delta": newip["protein_aligned_ipsae"]
                - oldip["protein_aligned_ipsae"],
                "baseline_reverse_ipsae2": oldip["ipsae21"],
                "crossover_reverse_ipsae2": newip["ipsae21"],
                "baseline_geometry": {
                    k: oldsite[k] for k in ("d1_A", "d2_A", "d3_A", "BD_deg", "phi_deg")
                },
                "crossover_geometry": {
                    k: newsite[k] for k in ("d1_A", "d2_A", "d3_A", "BD_deg", "phi_deg")
                },
            }
        )
    return {
        "label": label,
        "actual_seed": seed,
        "same_MSA_baseline_arm": baseline_arm,
        "baseline_physical_pass": old["physically_accepted"],
        "crossover_physical_pass": new["physically_accepted"],
        "baseline_positive_phi_AB": old["positive_phi_AB_assigned"],
        "crossover_positive_phi_AB": new["positive_phi_AB_assigned"],
        "baseline_confidence": old["confidence"],
        "crossover_confidence": new["confidence"],
        "confidence_deltas": conf,
        "max_absolute_confidence_scalar_delta": max(abs(v) for v in conf.values()),
        "all48_max_absolute_geometry_deltas": {
            k: max(abs(delta(k, rows_old[i][k], rows_new[i][k])) for i in rows_old)
            for k in METRICS
        },
        "sites": sites,
        "baseline_score": str(oldscore / "scores.json"),
        "crossover_score": str(newscore / "scores.json"),
    }


def publish(
    name: str, rows: list[dict[str, Any]], pending: list[str], failures: list[str]
) -> None:
    """Publish a separate immutable milestone without changing original review."""
    hashes: dict[str, str] = {}
    comparisons = [compare(r["label"], r["seed"], hashes) for r in rows]
    report = {
        "created_utc": datetime.now(timezone.utc).isoformat(),
        "completed_crossovers": len(rows),
        "pending": pending,
        "worker_failures": failures,
        "comparisons": comparisons,
        "native_artifact_hashes_reverified": hashes,
        "interpretation": "With identical saved server MSAs, Lightning inference appears comparable to upstream for these two WT seeds. "
        "This implicates the native MSA workflow as the likely major source of the original difference; "
        "no coordinate identity or powered equivalence is claimed. Native LOCAL workflow remains unqualified pending pairing diagnosis.",
        "limitation": "WT only, two seeds; four correlated sites are not independent replicates. No activity cutoff or validation.",
    }
    write(OUT / f"{name}.json", report)
    lines = [
        "# WT same-MSA crossover milestone",
        "",
        report["interpretation"],
        "",
        f"Completed {len(rows)}/4; pending: {', '.join(pending) or 'none'}.",
        "",
        "|Crossover|Seed|Physical pass|AB baseline→new|Max confidence scalar delta|All48 max distance delta Å|All48 max phi delta °|",
        "|---|---|---|---|---:|---:|---:|",
    ]
    for r in comparisons:
        geometry = r["all48_max_absolute_geometry_deltas"]
        lines.append(
            f"|{r['label']}|{r['actual_seed']}|{r['crossover_physical_pass']}|"
            f"{r['baseline_positive_phi_AB']}→{r['crossover_positive_phi_AB']}|"
            f"{r['max_absolute_confidence_scalar_delta']:.6f}|{max(geometry[k] for k in ('d1', 'd2', 'd3')):.6f}|"
            f"{geometry['herschlag_phi']:.6f}|"
        )
    lines += [
        "",
        "|Crossover|Seed|Site|Tier baseline→new|Protein-aligned ipSAE2 baseline→new|Δ ipSAE2|",
        "|---|---|---|---|---|---:|",
    ]
    for r in comparisons:
        for s in r["sites"]:
            lines.append(
                f"|{r['label']}|{r['actual_seed']}|{s['site']}|{s['baseline_tier']}→{s['crossover_tier']}|"
                f"{s['baseline_protein_aligned_ipsae2']:.6f}→{s['crossover_protein_aligned_ipsae2']:.6f}|"
                f"{s['protein_aligned_ipsae2_delta']:+.6f}|"
            )
    lines += [
        "",
        report["limitation"],
        "",
        "Geometry, both directional scores, exact native amide assignments and raw artifact hashes are preserved in matching JSON. "
        "The original twelve-model reports and canonical publication remain unchanged.",
    ]
    (OUT / f"{name}.md").write_text("\n".join(lines) + "\n")


def main() -> None:
    """Publish the current partial comparison, then aggregate four terminal cases."""
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--watch", action="store_true")
    args = parser.parse_args()
    config = read(OUT / "config.json")
    deadline = time.monotonic() + 7200
    published_partial = False
    while True:
        rows, pending = [], []
        failures = [str(p) for p in (OUT / "workers").glob("*failure.json")]
        for seed in SEEDS:
            for label in CELLS:
                path = OUT / "cases/WT" / f"actual_seed_{seed}" / label / "result.json"
                if path.exists():
                    rows.append(read(path))
                else:
                    pending.append(f"{seed}_{label}")
        terminal = not pending or bool(failures)
        if rows and (not published_partial or terminal):
            name = "final_review" if terminal else "partial_review"
            journal(
                config,
                "intent",
                f"Publish {name} with {len(rows)} completed crossover comparisons",
                "Reverify native hashes; exact same-provider pairing; original review immutable",
            )
            publish(name, rows, pending, failures)
            journal(
                config,
                "outcome",
                f"Published {name}",
                f"{len(rows)} comparisons; pending {pending}; failures {failures}",
            )
            published_partial = True
        if terminal or not args.watch:
            return
        if time.monotonic() > deadline:
            raise TimeoutError("Crossover completion collector exceeded two hours")
        time.sleep(45)


if __name__ == "__main__":
    logging.basicConfig(level=logging.INFO)
    main()
