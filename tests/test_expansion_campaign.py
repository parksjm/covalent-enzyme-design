"""Finite expansion requires exact human authorization and actual native gates."""

import copy
import json
from pathlib import Path
import subprocess

import pytest

from nyl12_covalent.expansion_campaign import generate, validate_generation_release
from nyl12_covalent.expansion_profiles import (
    SAMPLES_PER_PARENT,
    build_expansion_profiles,
)
from nyl12_covalent.ligandmpnn_pilot_audit import _pdb_sequences
from nyl12_covalent.tail_profile_gates import digest, write_new

from tail_profile_test_data import synthetic_baseline


def _release(tmp_path: Path) -> tuple[dict, dict, Path]:
    baseline = synthetic_baseline(tmp_path)
    manifest = {
        "baseline": baseline,
        "profiles": build_expansion_profiles(baseline),
        "source_sha256": baseline["source_sha256"],
    }
    path = tmp_path / "manifest.json"
    write_new(path, manifest)
    receipts = []
    parents = [baseline["templates"][i]["id"] for i in (0, 2)]
    for profile in manifest["profiles"]:
        for parent in parents:
            p = tmp_path / f"{profile}_{parent}.json"
            write_new(
                p,
                {
                    "accepted": True,
                    "sampled_sequences": 0,
                    "source_sha256": manifest["source_sha256"],
                    "profile_id": profile,
                    "parent": parent,
                },
            )
            receipts.append({"path": str(p), "sha256": digest(p)})
    gpu = tmp_path / "gpu.json"
    write_new(gpu, {"accepted": True, "holders": []})
    release = {
        "profile_ids": ["core14", "combined91"],
        "approved": True,
        "manifest_sha256": digest(path),
        "samples_per_parent": SAMPLES_PER_PARENT,
        "raw_budget": 24,
        "pi_mask_authorization": {
            "explicit_human_answer": True,
            "evidence": "Synthetic human answer for tests only",
            "protected_precursor_positions": {
                n: p["protected_precursor_positions"]
                for n, p in manifest["profiles"].items()
            },
        },
        "parent_ids": parents,
        "qualification_receipts": receipts,
        "gpu_probe": {"path": str(gpu), "sha256": digest(gpu)},
        "cuda_visible_devices": "synthetic",
        "seed": 2026113011,
    }
    return manifest, release, path


def test_release_requires_human_answer_and_exact_matrix(tmp_path: Path) -> None:
    manifest, release, path = _release(tmp_path)
    validate_generation_release(manifest, release, path)
    for field, value in (
        ("approved", False),
        ("raw_budget", 25),
        ("parent_ids", []),
        ("qualification_receipts", []),
    ):
        with pytest.raises(ValueError):
            validate_generation_release(manifest, {**release, field: value}, path)
    for field, value in (
        ("explicit_human_answer", False),
        ("evidence", ""),
        ("protected_precursor_positions", {}),
    ):
        changed = copy.deepcopy(release)
        changed["pi_mask_authorization"][field] = value
        with pytest.raises(ValueError):
            validate_generation_release(manifest, changed, path)


def test_combined_control_is_independently_released(tmp_path: Path) -> None:
    manifest, release, path = _release(tmp_path)
    release.update(
        profile_ids=["combined91"], samples_per_parent={"combined91": 4}, raw_budget=8
    )
    release["pi_mask_authorization"]["protected_precursor_positions"] = {
        "combined91": manifest["profiles"]["combined91"][
            "protected_precursor_positions"
        ]
    }
    release["qualification_receipts"] = release["qualification_receipts"][2:]
    validate_generation_release(manifest, release, path)
    with pytest.raises(ValueError):
        validate_generation_release(manifest, {**release, "raw_budget": 24}, path)


@pytest.mark.parametrize(
    "change", ["profile", "receipt_hash", "receipt_gate", "gpu_hash", "gpu_gate"]
)
def test_pins_and_scientific_gates(tmp_path: Path, change: str) -> None:
    manifest, release, path = _release(tmp_path)
    if change == "profile":
        manifest["profiles"]["core14"]["counts"]["fixed"] = 13
    elif change == "receipt_hash":
        release["qualification_receipts"][0]["sha256"] = "0" * 64
    elif change == "receipt_gate":
        row = release["qualification_receipts"][0]
        p = Path(row["path"])
        x = json.loads(p.read_text())
        x["sampled_sequences"] = 1
        p.write_text(json.dumps(x))
        row["sha256"] = digest(p)
    elif change == "gpu_hash":
        release["gpu_probe"]["sha256"] = "0" * 64
    else:
        p = Path(release["gpu_probe"]["path"])
        p.write_text(json.dumps({"accepted": True, "holders": [12]}))
        release["gpu_probe"]["sha256"] = digest(p)
    with pytest.raises(ValueError):
        validate_generation_release(manifest, release, path)


def test_finite_native_adapter_and_candidate_receipts(
    tmp_path: Path, monkeypatch: pytest.MonkeyPatch
) -> None:
    manifest, release, path = _release(tmp_path)
    release_path = tmp_path / "release.json"
    write_new(release_path, release)
    calls = []

    def native_run(argv: list[str], **kwargs: object) -> subprocess.CompletedProcess:
        calls.append(argv)
        if "--out_folder" in argv:
            destination = Path(argv[argv.index("--out_folder") + 1])
            pdb = Path(argv[argv.index("--pdb_path") + 1])
            native = _pdb_sequences(pdb)
            sequence = ":".join(native[c] for c in "ABCDEFGH")
            count = int(argv[argv.index("--number_of_batches") + 1])
            folder = destination / "seqs"
            folder.mkdir(parents=True)
            (folder / f"{pdb.stem}.fa").write_text(
                "".join(f">sample{i}\n{sequence}\n" for i in range(count + 1))
            )
        return subprocess.CompletedProcess(argv, 0)

    monkeypatch.setattr("nyl12_covalent.expansion_campaign.subprocess.run", native_run)
    out = tmp_path / "generation"
    generate(path, release_path, out)
    accepted = json.loads((out / "scientific_acceptance.json").read_text())
    assert accepted["accepted"] and accepted["raw_count"] == 24
    assert accepted["unique_count"] == 1
    assert accepted["MD_launched"] is False
    assert [a[a.index("--number_of_batches") + 1] for a in calls[1:]] == [
        "8",
        "8",
        "4",
        "4",
    ]
    assert [a[a.index("--seed") + 1] for a in calls[1:]] == [
        "2026113011",
        "2026113012",
    ] * 2
    pool = json.loads((out / "deduplicated_pool.json").read_text())
    assert pool[0]["candidate_id"] == "full_01"
    assert len(pool[0]["source_parents"]) == 2
    receipt = json.loads((out / "candidate_receipts/full_01.json").read_text())
    assert receipt["accepted"] and len(receipt["profile_ids"]) == 2
