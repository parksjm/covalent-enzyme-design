"""Adopt all144 completed native draws after the missing receipt-directory failure."""

from __future__ import annotations

import hashlib
import json
from pathlib import Path
import sys
from typing import Any

CAMPAIGN = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(CAMPAIGN / "source"))
from generate_balanced import (  # noqa: E402
    OLD,
    PROFILES,
    _fasta,
    _pdb_sequences,
    audit_sequence,
    digest,
    journal,
    verify_hashes,
    write_new,
)  # noqa: E402


def precursor_hash(record: dict[str, Any]) -> str:
    """Hash the exact canonical328residue precursor, preserving no sequence in output."""
    return hashlib.sha256(
        (record["alpha_sequence"] + record["beta_sequence"]).encode()
    ).hexdigest()


def write_receipts(
    output: Path, pool: list[dict[str, Any]], pins: dict[str, str]
) -> None:
    """Create the receipt directory explicitly before exclusive artifact writes."""
    (output / "candidate_receipts").mkdir(exist_ok=False)
    for record in pool:
        receipt = {
            "accepted": True,
            "candidate_id": record["candidate_id"],
            "profile_ids": record["profile_ids"],
            "source_sha256": pins,
            **{
                f"{k}_sha256": hashlib.sha256(record[k].encode()).hexdigest()
                for k in ("sequence", "alpha_sequence", "beta_sequence")
            },
        }
        write_new(
            output / "candidate_receipts" / f"{record['candidate_id']}.json", receipt
        )


def main() -> None:
    """Reaudit actual successful outputs, publish receipts and continue without resampling."""
    journal(
        "intent",
        "Adopt144completednativedraws",
        "All6nativeexit0; originalmissingreceiptdirectoryfailurepreserved",
    )
    plan = json.loads((CAMPAIGN / "plan.json").read_text())
    verify_hashes(plan["source_sha256"])
    manifest = json.loads((OLD / "generation_preparation/manifest.json").read_text())
    verify_hashes(manifest["source_sha256"])
    baseline = manifest["baseline"]
    output = CAMPAIGN / "generation"
    pool = json.loads((output / "deduplicated_pool.json").read_text())
    observed = set()
    native_hashes = {}
    for profile_id in PROFILES:
        profile = manifest["profiles"][profile_id]
        for parent_index in (0, 2):
            template = baseline["templates"][parent_index]
            tag = f"{profile_id}_{template['id']}"
            process_path = output / f"{tag}.process.json"
            if json.loads(process_path.read_text())["exit_code"] != 0:
                raise ValueError("Adoptionrequiresnativeexit0")
            fasta = output / tag / "seqs" / f"{Path(template['pdb']).stem}.fa"
            native = _pdb_sequences(Path(template["pdb"]))
            records = _fasta(fasta)
            if len(records) != 25 or records[0][1] != ":".join(
                native[c] for c in "ABCDEFGH"
            ):
                raise ValueError("Actualnative24drawreference/countmismatch")
            for _, sequence in records[1:]:
                audit_sequence(sequence, native, profile, baseline)
                observed.add(sequence)
            for path in (fasta, process_path, output / f"{tag}.command.json"):
                native_hashes[str(path)] = digest(path)
    if (
        len(pool) != 144
        or len(observed) != 144
        or observed != {r["sequence"] for r in pool}
    ):
        raise ValueError("Actual6FASTA144drawpoolmismatch")
    inventory_path = (
        CAMPAIGN.parents[1]
        / "analysis/nyl12_modeled_sequence_inventory_20261201/run02/inventory.json"
    )
    inventory = json.loads(inventory_path.read_text())
    prior_hashes = {row["precursor_sha256"] for row in inventory["observations"]}
    overlaps = [
        {"candidate": r["candidate_id"], "precursor_sha256": precursor_hash(r)}
        for r in pool
        if precursor_hash(r) in prior_hashes
    ]
    if overlaps:
        raise ValueError(f"New144cohortoverlapsactualmodeledcensus:{overlaps}")
    pins = {
        **manifest["source_sha256"],
        **plan["source_sha256"],
        **native_hashes,
        str(output / "deduplicated_pool.json"): digest(
            output / "deduplicated_pool.json"
        ),
        str(Path(__file__)): digest(Path(__file__)),
    }
    write_receipts(output, pool, pins)
    write_new(
        output / "scientific_acceptance.json",
        {
            "accepted": True,
            "raw_count": 144,
            "unique_count": 144,
            "profile_fixed_sites_and_four_copy_ties": True,
            "activity_validated": False,
            "distinct_precursors": 144,
            "distinct_mature_queries": len(
                {r[k] for r in pool for k in ("alpha_sequence", "beta_sequence")}
            ),
            "adopted_successful_native_strata": 6,
            "native_sampling_repeated": False,
            "prior_modeled_inventory": str(inventory_path),
            "prior_inventory_sha256": digest(inventory_path),
            "overlap_modeled75_designs_plus_WT": overlaps,
            "new_distinct_precursors_vs_inventory": 144,
        },
    )
    journal(
        "outcome",
        "Accepted144adoptednativedraws",
        "6FASTAfullprofileaudits; noresampling;144newversusindexed75plusWT",
    )


if __name__ == "__main__":
    main()
