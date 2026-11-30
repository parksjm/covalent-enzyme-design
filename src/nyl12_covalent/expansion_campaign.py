"""Finite native sampling after explicit matched-profile and resource releases."""

from __future__ import annotations

import hashlib
import json
import os
from pathlib import Path
import subprocess
from typing import Any

from .expansion_profiles import (
    PARENT_INDICES,
    SAMPLES_PER_PARENT,
    audit_expansion_sequence,
    build_expansion_profiles,
    validate_expansion_profile,
)
from .ligandmpnn_pilot_audit import _fasta, _pdb_sequences
from .tail_profile_campaign import deduplicate
from .tail_profile_gates import digest, native_flags, verify_hashes, write_new


def validate_generation_release(
    manifest: dict[str, Any], release: dict[str, Any], manifest_path: Path
) -> None:
    """Require exact PI policy, finite strata and native scientific acceptance.

    Args:
        manifest: Frozen prospective profile/parent manifest.
        release: Explicit PI policy evidence and bounded native-generation release.
        manifest_path: Unchanged prepared manifest bound by the release.
    """
    verify_hashes(manifest["source_sha256"])
    profiles = build_expansion_profiles(manifest["baseline"])
    if manifest["profiles"] != profiles:
        raise ValueError("Prepared expansion profiles differ from exact policy")
    names = release["profile_ids"]
    if names not in (["combined91"], ["core14"], ["core14", "combined91"]):
        raise ValueError("Require an exact declared comparison arm or both arms")
    selected = {name: profiles[name] for name in names}
    counts = {name: SAMPLES_PER_PARENT[name] for name in names}
    if (
        release["approved"] is not True
        or release["manifest_sha256"] != digest(manifest_path)
        or release["samples_per_parent"] != counts
        or release["raw_budget"] != 2 * sum(counts.values())
    ):
        raise ValueError("Exact approved finite expansion-arm release required")
    authority = release["pi_mask_authorization"]
    if authority["explicit_human_answer"] is not True or not authority["evidence"]:
        raise ValueError("Explicit human mask answer and evidence are required")
    if authority["protected_precursor_positions"] != {
        name: p["protected_precursor_positions"] for name, p in selected.items()
    }:
        raise ValueError("PI mask release does not bind exact protected identities")
    parents = [manifest["baseline"]["templates"][i]["id"] for i in PARENT_INDICES]
    if release["parent_ids"] != parents:
        raise ValueError("Matched maximum-bin/later-shoulder parents required")
    receipts = release["qualification_receipts"]
    expected = {(name, parent) for name in names for parent in parents}
    actual = set()
    for item in receipts:
        path = Path(item["path"])
        if digest(path) != item["sha256"]:
            raise ValueError("Native qualification receipt changed")
        receipt = json.loads(path.read_text())
        if (
            receipt["accepted"] is not True
            or receipt["sampled_sequences"] != 0
            or receipt["source_sha256"] != manifest["source_sha256"]
        ):
            raise ValueError("Native qualification/source acceptance mismatch")
        actual.add((receipt["profile_id"], receipt["parent"]))
    if len(receipts) != len(expected) or actual != expected:
        raise ValueError("Every exact profile/parent native forward is required")
    gpu = release["gpu_probe"]
    if digest(Path(gpu["path"])) != gpu["sha256"]:
        raise ValueError("Generation GPU probe receipt changed")
    probe = json.loads(Path(gpu["path"]).read_text())
    if probe["accepted"] is not True or probe["holders"]:
        raise ValueError("Generation GPU is not accepted idle")


def _receipts(
    pool: list[dict[str, Any]], manifest: dict[str, Any], output: Path
) -> None:
    native = _pdb_sequences(Path(manifest["baseline"]["templates"][0]["pdb"]))
    folder = output / "candidate_receipts"
    folder.mkdir()
    index = {}
    pins = {
        **manifest["source_sha256"],
        **{
            str(output / n): digest(output / n)
            for n in ("deduplicated_pool.json", "scientific_acceptance.json")
        },
    }
    for candidate in pool:
        for name in candidate["profile_ids"]:
            audit_expansion_sequence(
                candidate["sequence"],
                native,
                manifest["profiles"][name],
                manifest["baseline"],
            )
        receipt = {
            "accepted": True,
            "candidate_id": candidate["candidate_id"],
            "profile_ids": candidate["profile_ids"],
            "source_sha256": pins,
            **{
                f"{k}_sha256": hashlib.sha256(candidate[k].encode()).hexdigest()
                for k in ("sequence", "alpha_sequence", "beta_sequence")
            },
        }
        path = folder / f"{candidate['candidate_id']}.json"
        write_new(path, receipt)
        index[candidate["candidate_id"]] = {"path": str(path), "sha256": digest(path)}
    write_new(folder / "manifest.json", {"accepted": True, "candidate_receipts": index})


def generate(manifest_path: Path, release_path: Path, output: Path) -> None:
    """Generate the exact released arm budget, retaining every parent/profile lineage.

    Args:
        manifest_path: Frozen prospective manifest with both exact profile policies.
        release_path: Exact PI policy, per-arm qualifications and resource release.
        output: Fresh attempt directory, never an earlier result.
    """
    manifest = json.loads(manifest_path.read_text())
    release = json.loads(release_path.read_text())
    validate_generation_release(manifest, release, manifest_path)
    baseline = manifest["baseline"]
    environment = {
        **os.environ,
        **baseline["environment"],
        "CUDA_VISIBLE_DEVICES": release["cuda_visible_devices"],
    }
    output.mkdir(parents=True, exist_ok=False)
    write_new(output / "release.json", release)
    subprocess.run(
        [baseline["python"], "-c", "import torch; assert torch.cuda.is_available()"],
        env=environment,
        check=True,
    )
    samples = []
    for name in release["profile_ids"]:
        count = SAMPLES_PER_PARENT[name]
        profile = manifest["profiles"][name]
        for t_index, parent_index in enumerate(PARENT_INDICES):
            template = baseline["templates"][parent_index]
            tag = f"{name}_{template['id']}"
            job = output / tag
            argv = [
                baseline["python"],
                baseline["generation_engine"],
                *native_flags(
                    baseline,
                    profile,
                    template,
                    job,
                    profile_validator=validate_expansion_profile,
                ),
                "--temperature",
                "0.1",
                "--seed",
                str(release["seed"] + t_index),
                "--number_of_batches",
                str(count),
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
            native = _pdb_sequences(Path(template["pdb"]))
            records = _fasta(job / "seqs" / f"{Path(template['pdb']).stem}.fa")
            if len(records) != count + 1 or records[0][1] != ":".join(
                native[c] for c in "ABCDEFGH"
            ):
                raise ValueError("Native reference or exact finite draw count mismatch")
            for index, (header, sequence) in enumerate(records[1:], 1):
                samples.append(
                    {
                        **audit_expansion_sequence(sequence, native, profile, baseline),
                        "sample_id": f"expansion_{name}_{t_index}_{index}",
                        "source_parent": template["id"],
                        "parent": template["id"],
                        "native_header": header,
                        "mask_count": profile["counts"]["mutable"],
                    }
                )
    pool = deduplicate(samples)
    for index, candidate in enumerate(pool, 1):
        prefix = "fullctl" if release["profile_ids"] == ["combined91"] else "full"
        candidate["candidate_id"] = f"{prefix}_{index:02d}"
    write_new(output / "raw_samples.json", samples)
    write_new(output / "deduplicated_pool.json", pool)
    write_new(
        output / "scientific_acceptance.json",
        {
            "accepted": len(samples) == release["raw_budget"],
            "raw_count": len(samples),
            "unique_count": len(pool),
            "profile_fixed_sites_and_four_copy_ties": True,
            "manifest_sha256": digest(manifest_path),
            "release_sha256": digest(release_path),
            "predictions_launched": False,
            "MD_launched": False,
        },
    )
    _receipts(pool, manifest, output.resolve())
