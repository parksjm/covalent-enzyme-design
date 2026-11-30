"""Matched union-context sequence likelihoods across the three TS parents and ES."""

from __future__ import annotations

import json
import os
from pathlib import Path
import subprocess
from typing import Any

import numpy as np

from .ligandmpnn_pilot_audit import _pdb_sequences
from .relay_ensemble_sequences import summarize_score
from .tail_profile_gates import (
    audit_sequence,
    digest,
    native_flags,
    verify_hashes,
    write_new,
)


def score_flags(
    baseline: dict[str, Any],
    union: dict[str, Any],
    template: dict[str, Any],
    output: Path,
) -> list[str]:
    """Return the native scoring API, which has no symmetry-weight argument."""
    flags = native_flags(baseline, union, template, output)
    index = flags.index("--symmetry_weights")
    del flags[index : index + 2]
    return [
        *flags,
        "--seed",
        "2026113099",
        "--number_of_batches",
        "2",
        "--use_sequence",
        "1",
        "--autoregressive_score",
        "1",
        "--single_aa_score",
        "0",
        "--verbose",
        "0",
    ]


def projection_scores(
    stats: dict[str, Any], sequence: str, profiles: dict[str, Any]
) -> dict[str, Any]:
    """Project identical native logits onto explicitly labelled fixed denominators."""
    return {
        "common227": summarize_score(stats, sequence, profiles["control101"]["mask"]),
        "common237": summarize_score(stats, sequence, profiles["combined"]["mask"]),
        "profile_projections": {
            name: summarize_score(stats, sequence, profile["mask"])
            for name, profile in profiles.items()
        },
    }


def crossscore(
    manifest_path: Path,
    generation: Path,
    output: Path,
    wrapper: Path,
    gpu: str,
    journal_script: Path,
) -> None:
    """Score at most 48 generated genotypes plus WT on unchanged parent structures.

    All candidates and WT share the combined237 context mask and two matched
    decoding orders. NLL projections are sequence likelihoods, not energies.

    Args:
        manifest_path: Frozen generation preparation manifest.
        generation: Accepted finite native generation directory.
        output: New crossscore directory, never a previous attempt.
        wrapper: Frozen explicit-profile complete-sequence native score wrapper.
        gpu: Explicit authorized CUDA UUID.
        journal_script: Active append-only logger executable script.
    """
    manifest = json.loads(manifest_path.read_text())
    verify_hashes(manifest["source_sha256"])
    acceptance = generation / "scientific_acceptance.json"
    gate = json.loads(acceptance.read_text())
    if (
        gate["accepted"] is not True
        or gate["raw_count"] != 48
        or gate["manifest_sha256"] != digest(manifest_path)
    ):
        raise ValueError("Finite generation not accepted against exact source manifest")
    pool_path = generation / "deduplicated_pool.json"
    candidates = json.loads(pool_path.read_text())
    if len(candidates) != gate["unique_count"] or not 1 <= len(candidates) <= 48:
        raise ValueError("Unique scoring genotype count exceeds finite cohort")
    baseline, profiles = manifest["baseline"], manifest["profiles"]
    native = _pdb_sequences(Path(baseline["templates"][0]["pdb"]))
    wt = {
        "candidate_id": "WT",
        "sequence": ":".join(native[c] for c in "ABCDEFGH"),
        "profile_ids": list(profiles),
        "reference": True,
    }
    all_candidates = [wt, *[c for c in candidates if c["sequence"] != wt["sequence"]]]
    source = {
        **manifest["source_sha256"],
        **{
            str(Path(__file__).with_name(n).resolve()): digest(
                Path(__file__).with_name(n)
            )
            for n in (
                "tail_profile_crossscore.py",
                "tail_profile_gates.py",
                "relay_ensemble_sequences.py",
                "design_sequence_recovery.py",
                "prospective_tail_masks.py",
                "ligandmpnn_pilot_audit.py",
                "nyl12_sequence_protection.py",
                "__init__.py",
            )
        },
        str(wrapper.resolve()): digest(wrapper),
        str(pool_path.resolve()): digest(pool_path),
        str(acceptance.resolve()): digest(acceptance),
    }
    environment = {**os.environ, **baseline["environment"], "CUDA_VISIBLE_DEVICES": gpu}
    output.mkdir(parents=True, exist_ok=False)
    write_new(
        output / "protocol.json",
        {
            "source_sha256": source,
            "context_mask": "combined237_for_all_genotypes_and_WT_scoring_only",
            "common_denominators": [227, 237],
            "orders_per_parent": 2,
            "maximum_native_calls": 196,
            "not_generation_protocol": True,
            "activity_or_energy_claim": False,
        },
    )
    import torch

    orders = {}
    results = []
    for candidate in all_candidates:
        for profile_id in candidate["profile_ids"]:
            audit_sequence(
                candidate["sequence"], native, profiles[profile_id], baseline
            )
        rows = []
        for template in [*baseline["templates"], baseline["ES_template"]]:
            tag = f"{candidate['candidate_id']}_{template['id']}"
            destination = output / f"scores_{tag}"
            request = output / f"request_{tag}.json"
            argv = score_flags(baseline, profiles["combined"], template, destination)
            write_new(
                request,
                {
                    "baseline": baseline,
                    "profile": profiles["combined"],
                    "pdb": template["pdb"],
                    "sequence": candidate["sequence"],
                    "argv": argv,
                    "source_sha256": source,
                },
            )
            command = [baseline["python"], str(wrapper), str(request)]
            write_new(output / f"{tag}.command.json", command)
            journal = [
                baseline["python"],
                str(journal_script),
                "--log",
                str(journal_script.parents[1] / "output_agent_actions/20261021.jsonl"),
                "--agent",
                "tail_profile_qualification",
                "--permission-mode",
                "escalated",
                "--reason",
                "Root-approved bounded union237 scoring only, all3TSplusES",
                "--rollback",
                "Retain all score attempts and logs",
            ]
            subprocess.run(
                [
                    *journal,
                    "--phase",
                    "intent",
                    "--action",
                    "Execute matched native whole-sequence score",
                    "--result",
                    json.dumps(command),
                ],
                check=True,
            )
            try:
                with (output / f"{tag}.log").open("x") as handle:
                    process = subprocess.run(
                        command,
                        env=environment,
                        stdout=handle,
                        stderr=subprocess.STDOUT,
                        check=False,
                        timeout=600,
                    )
            except (OSError, subprocess.TimeoutExpired) as error:
                subprocess.run(
                    [
                        *journal,
                        "--phase",
                        "outcome",
                        "--action",
                        "Matched native score failed",
                        "--result",
                        repr(error),
                    ],
                    check=True,
                )
                write_new(output / f"{tag}.process.json", {"error": repr(error)})
                raise
            write_new(output / f"{tag}.process.json", {"exit_code": process.returncode})
            subprocess.run(
                [
                    *journal,
                    "--phase",
                    "outcome",
                    "--action",
                    "Matched native score returned",
                    "--result",
                    f"exit={process.returncode};output={destination}",
                ],
                check=True,
            )
            process.check_returncode()
            stats = torch.load(
                destination / f"{Path(template['pdb']).stem}.pt",
                map_location="cpu",
                weights_only=False,
            )
            order = np.asarray(stats["decoding_order"])
            if order.shape != (2, 1312):
                raise ValueError("Native crossscore lacks two complete decoding orders")
            if template["id"] in orders and not np.array_equal(
                orders[template["id"]], order
            ):
                raise ValueError("WT/candidate native decoding order mismatch")
            orders[template["id"]] = order.copy()
            rows.append(
                {
                    "template": template["id"],
                    "state": "ES" if template["id"] == "ES" else "TS",
                    **projection_scores(stats, candidate["sequence"], profiles),
                }
            )
        result = {
            "candidate_id": candidate["candidate_id"],
            "profile_ids": candidate["profile_ids"],
            "scores": rows,
        }
        write_new(output / f"{candidate['candidate_id']}_scores.json", result)
        results.append(result)
    write_new(output / "all_scores.json", results)
    write_new(
        output / "scientific_acceptance.json",
        {
            "accepted": True,
            "genotypes_including_WT": len(results),
            "states": 4,
            "two_matched_decoding_orders": True,
            "context_mask": "combined237_scoring_only",
            "common227_and_common237_reported": True,
            "no_energy_or_activity_claim": True,
            "source_sha256": source,
        },
    )
