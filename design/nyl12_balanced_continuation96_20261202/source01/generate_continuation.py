"""Generate the prospective96 cohort with the qualified immutable native helpers."""

from __future__ import annotations

from datetime import datetime, timezone
import hashlib
import json
import os
from pathlib import Path
import shutil
import subprocess
import sys
from typing import Any

ROOT = Path("/data/jpc/covalent-enzyme-design")
CAMPAIGN = Path(__file__).resolve().parents[1]
OLD = ROOT / "design/nyl12_tail_pilot_20261129"
sys.path.insert(0, str(OLD / "generation_source/release01/src"))
from nyl12_covalent.tail_profile_campaign import deduplicate  # noqa: E402
from nyl12_covalent.tail_profile_gates import (  # noqa: E402
    audit_sequence,
    digest,
    native_flags,
    verify_hashes,
    write_new,
)  # noqa: E402
from nyl12_covalent.ligandmpnn_pilot_audit import _fasta, _pdb_sequences  # noqa: E402

PROFILES = ("control101", "L235_only", "combined")
GPU = "GPU-ec7e1af2-0974-2893-d34b-411eee82bbd6"


def journal(phase: str, action: str, result: str) -> None:
    """Append each independently gated native action to the active journal."""
    subprocess.run(
        [
            sys.executable,
            str(ROOT / "scripts/record_agent_action.py"),
            "--log",
            str(ROOT / "output_agent_actions/20261021.jsonl"),
            "--agent",
            "balanced_expansion",
            "--phase",
            phase,
            "--action",
            action,
            "--permission-mode",
            "escalated",
            "--reason",
            "User large batch; lead approved96balanced draws within48h",
            "--rollback",
            "Preserve immutable attempts; no prior work modified",
            "--result",
            result,
        ],
        check=True,
    )


def main() -> None:
    """Execute six audited native strata and retain source-bound sequence receipts."""
    plan = json.loads((CAMPAIGN / "plan.json").read_text())
    verify_hashes(plan["source_sha256"])
    if datetime.now(timezone.utc) >= datetime.fromisoformat(plan["deadline"]):
        raise TimeoutError("Finite48hour allocation expired")
    manifest_path = OLD / "generation_preparation/manifest.json"
    manifest = json.loads(manifest_path.read_text())
    verify_hashes(manifest["source_sha256"])
    baseline = manifest["baseline"]
    environment = {
        **os.environ,
        **baseline["environment"],
        "CUDA_VISIBLE_DEVICES": GPU,
        "PYTHONDONTWRITEBYTECODE": "1",
    }
    output = CAMPAIGN / "generation"
    output.mkdir(exist_ok=False)
    if shutil.disk_usage(CAMPAIGN).free < 150 * 1024**3:
        raise RuntimeError("Require150GiB free for bounded native/Amber cohort")
    guard = ROOT / "src/nyl12_covalent/design_gpu_guard.py"
    argv = [
        baseline["python"],
        str(guard),
        "--gpu",
        GPU,
        "--minimum-free-bytes",
        str(40 * 1024**3),
    ]
    journal("intent", "Exact LigandMPNN CUDA allocation guard", json.dumps(argv))
    probe = subprocess.run(
        argv, env=environment, capture_output=True, text=True, timeout=60, check=False
    )
    (output / "cuda_probe.stdout").write_text(probe.stdout)
    (output / "cuda_probe.stderr").write_text(probe.stderr)
    journal(
        "outcome", "Exact LigandMPNN CUDA allocation guard", f"exit={probe.returncode}"
    )
    probe.check_returncode()
    if json.loads(probe.stdout)["accepted"] is not True:
        raise RuntimeError("Generation GPU not accepted idle")
    samples = []
    for profile_id in PROFILES:
        profile = manifest["profiles"][profile_id]
        for parent_index in (0, 2):
            template = baseline["templates"][parent_index]
            tag = f"{profile_id}_{template['id']}"
            qualification = (
                OLD / "native_qualification01" / tag / "scientific_acceptance.json"
            )
            receipt = json.loads(qualification.read_text())
            if (
                receipt["accepted"] is not True
                or receipt["source_sha256"] != manifest["source_sha256"]
            ):
                raise ValueError("Exact native profile/parent qualification required")
            job = output / tag
            argv = [
                baseline["python"],
                baseline["generation_engine"],
                *native_flags(baseline, profile, template, job),
                "--temperature",
                "0.1",
                "--seed",
                str(2026120201 + parent_index),
                "--number_of_batches",
                "16",
                "--save_stats",
                "1",
                "--pack_side_chains",
                "0",
            ]
            write_new(output / f"{tag}.command.json", argv)
            journal("intent", "Generate16native balanced stratum", json.dumps(argv))
            with (output / f"{tag}.log").open("x") as log:
                process = subprocess.run(
                    argv,
                    env=environment,
                    stdout=log,
                    stderr=subprocess.STDOUT,
                    timeout=1800,
                    check=False,
                )
            write_new(output / f"{tag}.process.json", {"exit_code": process.returncode})
            journal(
                "outcome",
                "Generate16native balanced stratum",
                f"{tag};exit={process.returncode}",
            )
            process.check_returncode()
            native = _pdb_sequences(Path(template["pdb"]))
            records = _fasta(job / "seqs" / f"{Path(template['pdb']).stem}.fa")
            if len(records) != 17 or records[0][1] != ":".join(
                native[c] for c in "ABCDEFGH"
            ):
                raise ValueError("Native reference or16draw count mismatch")
            for index, (header, sequence) in enumerate(records[1:], 1):
                samples.append(
                    {
                        **audit_sequence(sequence, native, profile, baseline),
                        "sample_id": f"{tag}_{index:02d}",
                        "source_parent": template["id"],
                        "parent": template["id"],
                        "native_header": header,
                        "mask_count": profile["counts"]["mutable"],
                    }
                )
    pool = deduplicate(samples)
    # Round-robin six strata so every finite wave and the first three canaries are balanced.
    strata = [
        [
            x
            for x in pool
            if x["profile_ids"] == [p]
            and x["source_parents"] == [baseline["templates"][t]["id"]]
        ]
        for t in (0, 2)
        for p in PROFILES
    ]
    if len(samples) != 96 or len(pool) != 96 or any(len(s) != 16 for s in strata):
        raise ValueError(
            "Require96distinctnewdraws and16perstratum; no silent replenishment"
        )
    pool = [strata[s][i] for i in range(16) for s in range(6)]
    # Exact prospective deduplication includes all216 ranking sequences and the
    # earlier modeled inventory, so excluded historical designs cannot reappear.
    ranking_path = Path(plan["dedup_ranking"])
    ranking = json.loads(ranking_path.read_text())
    ranked_records = [*ranking["ranked"], *ranking["rejections"]]
    prior_hashes = {r["sequence_sha256"] for r in ranked_records}
    if len(prior_hashes) != 216:
        raise ValueError("Expected216distinct pinned ranking precursor hashes")
    inventory = json.loads(Path(plan["dedup_inventory"]).read_text())
    prior_hashes.update(r["precursor_sha256"] for r in inventory["observations"])
    overlaps = [
        r["sample_id"]
        for r in pool
        if hashlib.sha256(
            (r["alpha_sequence"] + r["beta_sequence"]).encode()
        ).hexdigest()
        in prior_hashes
    ]
    if overlaps:
        raise ValueError(f"New96overlapspriorqualifiedinventory:{overlaps}")
    for i, record in enumerate(pool, 1):
        record["candidate_id"] = f"continued_{i:03d}"
    write_new(output / "raw_samples.json", samples)
    write_new(output / "deduplicated_pool.json", pool)
    pins = {
        **manifest["source_sha256"],
        **plan["source_sha256"],
        str(output / "deduplicated_pool.json"): digest(
            output / "deduplicated_pool.json"
        ),
    }
    (output / "candidate_receipts").mkdir(exist_ok=False)
    for record in pool:
        receipt: dict[str, Any] = {
            "accepted": True,
            "candidate_id": record["candidate_id"],
            "profile_ids": record["profile_ids"],
            "source_sha256": pins,
        }
        receipt.update(
            {
                f"{k}_sha256": hashlib.sha256(record[k].encode()).hexdigest()
                for k in ("sequence", "alpha_sequence", "beta_sequence")
            }
        )
        write_new(
            output / "candidate_receipts" / f"{record['candidate_id']}.json", receipt
        )
    write_new(
        output / "scientific_acceptance.json",
        {
            "accepted": True,
            "raw_count": 96,
            "unique_count": 96,
            "profile_fixed_sites_and_four_copy_ties": True,
            "activity_validated": False,
            "dedup_fixed_ranking_universe": 216,
            "dedup_prior_hashes": len(prior_hashes),
            "overlap_prior_sequences": overlaps,
            "distinct_precursors": 96,
            "distinct_mature_queries": len(
                {x[k] for x in pool for k in ("alpha_sequence", "beta_sequence")}
            ),
        },
    )
    journal(
        "outcome",
        "Continuation96generation accepted",
        str(output / "scientific_acceptance.json"),
    )


if __name__ == "__main__":
    main()
