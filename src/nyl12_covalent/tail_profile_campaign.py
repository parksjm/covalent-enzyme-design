"""Finite profile preparation and generation using the frozen native engine."""

from __future__ import annotations

import json
import logging
import os
from pathlib import Path
import subprocess
from typing import Any

from .ligandmpnn_pilot_audit import _fasta, _pdb_sequences
from .prospective_tail_masks import build_profiles
from .tail_profile_gates import (
    audit_sequence,
    digest,
    native_flags,
    validate_baseline,
    verify_hashes,
    write_new,
)

LOGGER = logging.getLogger(__name__)


def prepare(baseline_path: Path, output: Path) -> None:
    """Prepare frozen profile/parent requests without launching native science.

    Args:
        baseline_path: Existing three-template generation manifest.
        output: New prepared campaign directory.
    """
    baseline_path = baseline_path.resolve()
    baseline = json.loads(baseline_path.read_text())
    validate_baseline(baseline)
    verify_hashes(baseline["source_sha256"])
    sources = [
        baseline_path,
        Path(__file__),
        *[
            Path(__file__).with_name(n)
            for n in (
                "tail_profile_gates.py",
                "tail_profile_native.py",
                "prospective_tail_masks.py",
                "design_sequence_recovery.py",
                "ligandmpnn_pilot_audit.py",
                "nyl12_sequence_protection.py",
            )
        ],
        Path(__file__).parents[2] / "scripts/run_nyl12_tail_profiles.py",
        Path(__file__).parents[2] / "scripts/score_nyl12_tail_sequence.py",
        Path(__file__).parents[2] / "scripts/run_nyl12_tail_native_batch.py",
    ]
    hashes = {
        **baseline["source_sha256"],
        **{str(p.resolve()): digest(p) for p in sources},
    }
    for template in baseline["templates"]:
        hashes[template["pdb"]] = digest(Path(template["pdb"]))
    engine = Path(baseline["generation_engine"]).parent
    for name in ("run.py", "data_utils.py", "model_utils.py"):
        hashes[str(engine / name)] = digest(engine / name)
    profiles = build_profiles(baseline)
    output.mkdir(parents=True, exist_ok=False)
    requests = []
    for profile in profiles.values():
        for template in (baseline["templates"][0], baseline["templates"][2]):
            request = output / f"qualify_{profile['profile_id']}_{template['id']}.json"
            write_new(
                request,
                {
                    "baseline": baseline,
                    "profile": profile,
                    "template": template,
                    "source_sha256": hashes,
                },
            )
            requests.append(str(request.resolve()))
    write_new(
        output / "manifest.json",
        {
            "schema_version": 1,
            "status": "prepared_native_qualification_required",
            "baseline": baseline,
            "profiles": profiles,
            "qualification_requests": requests,
            "source_sha256": hashes,
            "target_phi_sign": 1,
            "generation_authorized": False,
            "predictions_launched": False,
            "samples_per_parent_profile": 6,
            "raw_budget": 48,
            "proposed_parent_ids": [baseline["templates"][i]["id"] for i in (0, 2)],
        },
    )
    LOGGER.info("Prepared %d native profile/parent requests", len(requests))


def validate_release(
    manifest: dict[str, Any], release: dict[str, Any], manifest_path: Path
) -> list[dict[str, Any]]:
    """Require explicit finite lead release and eight successful native gates."""
    verify_hashes(manifest["source_sha256"])
    if release["approved"] is not True or release["manifest_sha256"] != digest(
        manifest_path
    ):
        raise ValueError("Explicit release does not approve this prepared manifest")
    if release["samples_per_parent_profile"] != 6 or release["raw_budget"] != 48:
        raise ValueError("Bounded pilot requires six samples in eight strata, 48 total")
    profiles = release["profile_ids"]
    if len(profiles) != len(set(profiles)) or set(profiles) != set(
        manifest["profiles"]
    ):
        raise ValueError("Matched pilot requires each of the four explicit profiles")
    parents = release["parent_ids"]
    if parents != manifest["proposed_parent_ids"]:
        raise ValueError("Release must retain actual maximum and later parent")
    receipts = release["qualification_receipts"]
    if len(receipts) != len(profiles) * len(parents):
        raise ValueError("Every profile/parent requires a native receipt")
    accepted = set()
    for item in receipts:
        path = Path(item["path"])
        if digest(path) != item["sha256"]:
            raise ValueError("Qualification receipt changed")
        receipt = json.loads(path.read_text())
        if (
            receipt["accepted"] is not True
            or receipt["source_sha256"] != manifest["source_sha256"]
        ):
            raise ValueError("Qualification not accepted against frozen source closure")
        accepted.add((receipt["profile_id"], receipt["parent"]))
    if accepted != {(p, t) for p in profiles for t in parents}:
        raise ValueError("Qualification profile/parent matrix incomplete")
    gpu = release["gpu_probe"]
    if (
        digest(Path(gpu["path"])) != gpu["sha256"]
        or json.loads(Path(gpu["path"]).read_text())["accepted"] is not True
    ):
        raise ValueError("Root GPU probe not accepted")
    return [t for t in manifest["baseline"]["templates"] if t["id"] in parents]


def deduplicate(samples: list[dict[str, Any]]) -> list[dict[str, Any]]:
    """Deduplicate whole genotypes while retaining all arm and parent lineages."""
    pool: dict[str, dict[str, Any]] = {}
    for sample in samples:
        key = sample["sequence"]
        if key not in pool:
            pool[key] = {
                **sample,
                "candidate_id": f"tail_{len(pool) + 1:02d}",
                "lineage": [],
                "source_parents": [],
                "profile_ids": [],
                "strata": [],
            }
        candidate = pool[key]
        candidate["lineage"].append(sample["sample_id"])
        for field, value in (
            ("source_parents", sample["source_parent"]),
            ("profile_ids", sample["profile_id"]),
        ):
            if value not in candidate[field]:
                candidate[field].append(value)
        candidate["strata"].append(
            {
                k: sample[k]
                for k in ("sample_id", "source_parent", "profile_id", "mask_count")
            }
        )
    return list(pool.values())


def generate(manifest_path: Path, release_path: Path, output: Path) -> None:
    """Execute the finite native pilot, preserving process and scientific gates.

    Args:
        manifest_path: Prepared manifest with complete frozen source closure.
        release_path: Explicit lead budget, resource and qualification release.
        output: New attempt directory, never an existing scientific output.
    """
    manifest = json.loads(manifest_path.read_text())
    release = json.loads(release_path.read_text())
    templates = validate_release(manifest, release, manifest_path)
    baseline = manifest["baseline"]
    environment = {**os.environ, **baseline["environment"]}
    environment["CUDA_VISIBLE_DEVICES"] = release["cuda_visible_devices"]
    output.mkdir(parents=True, exist_ok=False)
    write_new(output / "release.json", release)
    subprocess.run(
        [
            baseline["python"],
            "-c",
            "import torch; assert torch.cuda.is_available(), 'Released CUDA required'",
        ],
        env=environment,
        check=True,
    )
    samples = []
    # Match generation seed across profiles within each parent.
    for p_index, profile_id in enumerate(release["profile_ids"]):
        profile = manifest["profiles"][profile_id]
        for t_index, template in enumerate(templates):
            tag = f"{profile_id}_{template['id']}"
            job = output / tag
            argv = [
                baseline["python"],
                baseline["generation_engine"],
                *native_flags(baseline, profile, template, job),
                "--temperature",
                "0.1",
                "--seed",
                str(release["seed"] + t_index),
                "--number_of_batches",
                "6",
                "--save_stats",
                "1",
                "--pack_side_chains",
                "0",
            ]
            write_new(output / f"{tag}.command.json", argv)
            with (output / f"{tag}.log").open("x") as handle:
                process = subprocess.run(
                    argv,
                    env=environment,
                    stdout=handle,
                    stderr=subprocess.STDOUT,
                    check=False,
                    timeout=1800,
                )
            write_new(output / f"{tag}.process.json", {"exit_code": process.returncode})
            process.check_returncode()
            records = _fasta(job / "seqs" / f"{Path(template['pdb']).stem}.fa")
            native = _pdb_sequences(Path(template["pdb"]))
            if len(records) != 7 or records[0][1] != ":".join(
                native[c] for c in "ABCDEFGH"
            ):
                raise ValueError("Native sequence or finite sample count mismatch")
            for index, (header, sequence) in enumerate(records[1:], 1):
                samples.append(
                    {
                        **audit_sequence(sequence, native, profile, baseline),
                        "sample_id": f"tail_{p_index}_{t_index}_{index}",
                        "source_parent": template["id"],
                        "parent": template["id"],
                        "native_header": header,
                        "mask_count": profile["counts"]["mutable"],
                    }
                )
    pool = deduplicate(samples)
    write_new(output / "raw_samples.json", samples)
    write_new(output / "deduplicated_pool.json", pool)
    write_new(
        output / "scientific_acceptance.json",
        {
            "accepted": len(samples) == 48,
            "raw_count": len(samples),
            "unique_count": len(pool),
            "profile_fixed_sites_and_four_copy_ties": True,
            "crossscoring": "pending",
            "predictions_launched": False,
            "manifest_sha256": digest(manifest_path),
            "release_sha256": digest(release_path),
        },
    )
