"""Extract a finite, sequence-free morning report from frozen tail evidence."""

from __future__ import annotations

import csv
import hashlib
import json
import logging
from collections import Counter, defaultdict
from datetime import datetime, timezone
from pathlib import Path
import sys

ROOT = Path("/data/jpc/covalent-enzyme-design")
CAMPAIGN = ROOT / "design/nyl12_tail_pilot_20261129"
ART = CAMPAIGN / "downstream/release02"
SOURCE = ART / "source"
OUT = Path(__file__).resolve().parent
sys.path.insert(0, str(SOURCE / "metrics"))
from biological_views import export_biological  # noqa: E402
from cohort_metrics import collect_rmsd  # noqa: E402
from render_metrics import main as render_native  # noqa: E402
from relaxed_metrics import summarize_relaxed_sites  # noqa: E402


def read(path: Path) -> dict:
    """Read an authoritative JSON object."""
    return json.loads(path.read_text())


def save(name: str, value: object) -> None:
    """Write a sequence-free derived JSON report."""
    (OUT / name).write_text(json.dumps(value, indent=2, allow_nan=False) + "\n")


def table(name: str, rows: list[dict]) -> None:
    """Write heterogeneous flat rows as a CSV table."""
    with (OUT / name).open("w", newline="") as handle:
        writer = csv.DictWriter(
            handle, fieldnames=list(dict.fromkeys(k for r in rows for k in r))
        )
        writer.writeheader()
        writer.writerows(rows)


def run() -> None:
    """Recover native geometry and every accepted Amber pair without calculations."""
    link = OUT / "native_ipsae2"
    link.symlink_to(ART / "metrics/native_ipsae2", target_is_directory=True)
    render_native(CAMPAIGN / "upstream/cases", OUT, 98, True)
    state_path = CAMPAIGN / "downstream/release03/state/state.json"
    state = read(state_path)
    metadata_path = ART / "cohort_metadata.json"
    metadata = {r["case_id"]: r for r in read(metadata_path)["cases"]}
    native = {r["case"]: r for r in read(OUT / "native_full_metrics.json")["cases"]}
    status, sites, all_amides, complete = [], [], [], []
    failures = {"A": Counter(), "B": Counter()}
    inputs = {
        str(p): hashlib.sha256(p.read_bytes()).hexdigest()
        for p in [
            state_path,
            metadata_path,
            ART / "parent_templates.json",
            ART / "source_parents.json",
            OUT / "extract.py",
        ]
    }
    for cid, attrs in metadata.items():
        st = state["cases"][cid]
        row = {
            "case": cid,
            "candidate": attrs["candidate"],
            "seed": attrs["seed"],
            "profiles": "|".join(attrs["profile_ids"]) or "WT",
            "source_parents": "|".join(attrs["source_parents"]),
            "mutation_count": attrs["mutation_count"],
        }
        for stage, detail in st.items():
            row[stage] = detail["status"]
            if detail.get("error"):
                row[stage + "_error"] = detail["error"]
        if cid in native:
            n = native[cid]
            row.update(
                native_AB=n["positive_phi_AB_assigned"],
                native_accepted=n["physically_accepted"],
                native_iptm=n["native_confidence"]["iptm"],
                native_ligand_iptm=n["native_confidence"]["ligand_iptm"],
            )
            for site in n["sites"]:
                sites.append({"stage": "native", **site["summary"]})
        receipt = ART / "amber" / cid / "scientific_acceptance.json"
        if receipt.exists():
            a = read(receipt)
            inputs[str(receipt)] = hashlib.sha256(receipt.read_bytes()).hexdigest()
            before, after = (
                a["postprocess"]["snapshots"][k] for k in ["before", "after"]
            )
            assert (
                after["target_phi_sign"] == 1
                and len(after["all_amide_site_rows"]) == 48
            )
            row.update(
                before_AB=before["assigned_ab_count"],
                after_AB=after["assigned_ab_count"],
                force_converged=a["force_converged"],
                chemical_accepted=a["chemical_after_accepted"],
                assembly_accepted=a["endpoint_assembly_accepted"],
                rms_gradient=a["relaxation"]["final_rms_gradient"],
            )
            base = ART / "amber" / cid / "postprocess/canonical_before_after"
            model = base / f"{cid}_after/canonical_mature_local.pdb"
            site_rows, _, _ = summarize_relaxed_sites(
                cid, native[cid]["native_cif"], after, before, model, failures
            )
            sites.extend(site_rows)
            for snap in ["before", "after"]:
                for geom in a["postprocess"]["snapshots"][snap]["all_amide_site_rows"]:
                    all_amides.append({"case": cid, "stage": snap, **geom})
                export_biological(
                    base / f"{cid}_{snap}/canonical_mature_local.pdb",
                    OUT / "inspection" / cid / f"{snap}_biological_Thr233.pdb",
                )
            complete.append({"case": cid, "status": "completed"})
        status.append(row)
    table("cases.csv", status)
    table("combined_sites.csv", sites)
    save("cases.json", status)
    save("Amber_all_amides.json", all_amides)
    rmsd = collect_rmsd(
        SOURCE,
        OUT,
        ART / "amber",
        complete,
        ART / "parent_templates.json",
        ART / "source_parents.json",
    )
    arms = defaultdict(Counter)
    candidates = defaultdict(list)
    for r in status:
        a = arms[r["profiles"]]
        a["planned"] += 1
        a["native_complete"] += int("native_AB" in r)
        a["native_accepted"] += int(r.get("native_accepted") is True)
        a["native_AB_sites"] += r.get("native_AB") or 0
        a["native_all4"] += int(r.get("native_AB") == 4)
        if "after_AB" in r:
            a["Amber_complete"] += 1
            a["after_AB_sites"] += r["after_AB"]
            a["after_all4"] += int(r["after_AB"] == 4)
        candidates[r["candidate"]].append(r)
    paired = {
        c: rows for c, rows in candidates.items() if all("after_AB" in r for r in rows)
    }
    summary = {
        "observed_utc": datetime.now(timezone.utc).isoformat(),
        "target_phi_sign": 1,
        "controller_status": state["status"],
        "arms": dict(arms),
        "native_distinct_candidates": len(
            {r["candidate"] for r in status if "native_AB" in r}
        ),
        "native_both_seeds": sum(
            all("native_AB" in r for r in rs) for rs in candidates.values()
        ),
        "Amber_distinct_candidates": len(
            {r["candidate"] for r in status if "after_AB" in r}
        ),
        "Amber_both_seeds": len(paired),
        "paired_candidates": list(paired),
        "all_parent_RMSD": rmsd,
        "inputs_sha256": inputs,
        "limitations": [
            "Native confidence only; Amber does not recalculate confidence.",
            "Cutoff failures are not scientific rejections.",
            "Unbalanced partial cohort cannot establish a tail causal effect.",
            "0/24 L235-enabled genotypes mutated L235; no substitution effect tested.",
        ],
    }
    save("summary.json", summary)
    logging.info(
        "Extracted %d native, %d Amber; all-parent comparison exit %d",
        len(native),
        len(complete),
        rmsd["exit_status"],
    )


if __name__ == "__main__":
    logging.basicConfig(level=logging.INFO)
    run()
