"""Explicit prospective gates leave the historical protected cohort intact."""

import copy
import json
from pathlib import Path

import pytest

from nyl12_covalent.ligandmpnn_pilot_audit import _pdb_sequences
from nyl12_covalent.prospective_tail_masks import build_profiles
from nyl12_covalent.relay_ensemble_sequences import audit_sequence as legacy_audit
from nyl12_covalent.tail_profile_campaign import deduplicate, validate_release
from nyl12_covalent.tail_profile_gates import (
    audit_sequence,
    digest,
    native_flags,
    validate_baseline,
    validate_profile,
    verify_hashes,
    write_new,
)

from tail_profile_test_data import synthetic_baseline


@pytest.fixture
def baseline(tmp_path: Path) -> dict:
    return synthetic_baseline(tmp_path)


def _sequence(native: dict, position: int) -> str:
    sequence = native["A"] + native["E"]
    changed = (
        sequence[: position - 1]
        + ("A" if sequence[position - 1] != "A" else "V")
        + sequence[position:]
    )
    return ":".join([changed[:232]] * 4 + [changed[232:]] * 4)


@pytest.mark.parametrize(
    "name,position,accepted",
    [
        ("control101", 221, False),
        ("tail_only", 221, True),
        ("tail_only", 235, False),
        ("L235_only", 235, True),
        ("L235_only", 221, False),
        ("combined", 229, True),
        ("combined", 235, True),
    ],
)
def test_release_is_explicit(
    baseline: dict, name: str, position: int, accepted: bool
) -> None:
    profiles = build_profiles(baseline)
    native = _pdb_sequences(Path(baseline["templates"][0]["pdb"]))
    sequence = _sequence(native, position)
    if accepted:
        assert (
            audit_sequence(sequence, native, profiles[name], baseline)["mutation_count"]
            == 1
        )
        with pytest.raises(ValueError, match="protected"):
            legacy_audit(sequence, native, profiles[name]["mask"])
    else:
        with pytest.raises(ValueError, match="profile-protected"):
            audit_sequence(sequence, native, profiles[name], baseline)


@pytest.mark.parametrize(
    "position", [1, 113, 156, 186, 230, 231, 232, 233, 234, 272, 273, 274, 275, 276]
)
def test_every_profile_retains_other_locks(baseline: dict, position: int) -> None:
    native = _pdb_sequences(Path(baseline["templates"][0]["pdb"]))
    for profile in build_profiles(baseline).values():
        with pytest.raises(ValueError, match="profile-protected"):
            audit_sequence(_sequence(native, position), native, profile, baseline)


def test_ties_mask_and_native_flags(baseline: dict, tmp_path: Path) -> None:
    profile = build_profiles(baseline)["combined"]
    validate_profile(profile, baseline)
    native = _pdb_sequences(Path(baseline["templates"][0]["pdb"]))
    chains = _sequence(native, 235).split(":")
    chains[5] = native["F"]
    with pytest.raises(ValueError, match="ties"):
        audit_sequence(":".join(chains), native, profile, baseline)
    flags = native_flags(baseline, profile, baseline["templates"][0], tmp_path)
    values = dict(zip(flags[::2], flags[1::2], strict=True))
    assert values["--symmetry_weights"].split("|") == ["1,0,0,0"] * 237
    assert "E3,F3,G3,H3" in values["--symmetry_residues"]
    assert values["--ligand_mpnn_use_side_chain_context"] == "1"
    assert values["--ligand_mpnn_use_atom_context"] == "1"
    profile["mask"]["alpha"].append(156)
    with pytest.raises(ValueError, match="exact approved"):
        validate_profile(profile, baseline)


def test_parent_mapping_and_phi(baseline: dict) -> None:
    validate_baseline(baseline)
    for field, value in [("target_phi_sign", -1), ("RFD3", True)]:
        changed = {**baseline, field: value}
        with pytest.raises(ValueError):
            validate_baseline(changed)
    changed = copy.deepcopy(baseline)
    changed["templates"][0]["pdb"] = baseline["templates"][2]["pdb"]
    with pytest.raises(ValueError, match="parser receipt"):
        validate_baseline(changed)


def test_hashes_and_append_only(tmp_path: Path) -> None:
    path = tmp_path / "source.json"
    write_new(path, {"accepted": True})
    verify_hashes({str(path): digest(path)})
    with pytest.raises(FileExistsError):
        write_new(path, {})
    with pytest.raises(ValueError, match="hash mismatch"):
        verify_hashes({str(path): "0" * 64})
    with pytest.raises(ValueError, match="Nonempty"):
        verify_hashes({})


def test_global_dedup_keeps_all_strata() -> None:
    a = {
        "sequence": "same",
        "sample_id": "one",
        "source_parent": "max",
        "profile_id": "tail_only",
        "mask_count": 236,
    }
    b = {
        **a,
        "sample_id": "two",
        "source_parent": "later",
        "profile_id": "combined",
        "mask_count": 237,
    }
    pool = deduplicate([a, b])
    assert len(pool) == 1
    assert pool[0]["profile_ids"] == ["tail_only", "combined"]
    assert pool[0]["source_parents"] == ["max", "later"]
    assert len(pool[0]["strata"]) == 2


def test_native_release_matrix(baseline: dict, tmp_path: Path) -> None:
    manifest = {
        "source_sha256": {
            str(Path(baseline["fixture_manifest_path"])): digest(
                Path(baseline["fixture_manifest_path"])
            )
        },
        "profiles": build_profiles(baseline),
        "proposed_parent_ids": [baseline["templates"][i]["id"] for i in (0, 2)],
        "baseline": baseline,
    }
    path = tmp_path / "manifest.json"
    write_new(path, manifest)
    gpu = tmp_path / "gpu.json"
    write_new(gpu, {"accepted": True})
    receipts = []
    for name in manifest["profiles"]:
        for parent in manifest["proposed_parent_ids"]:
            receipt = tmp_path / f"{name}_{parent}.json"
            write_new(
                receipt,
                {
                    "accepted": True,
                    "profile_id": name,
                    "parent": parent,
                    "source_sha256": manifest["source_sha256"],
                },
            )
            receipts.append({"path": str(receipt), "sha256": digest(receipt)})
    release = {
        "approved": True,
        "manifest_sha256": digest(path),
        "samples_per_parent_profile": 6,
        "raw_budget": 48,
        "profile_ids": list(manifest["profiles"]),
        "parent_ids": manifest["proposed_parent_ids"],
        "qualification_receipts": receipts,
        "gpu_probe": {"path": str(gpu), "sha256": digest(gpu)},
    }
    assert len(validate_release(manifest, release, path)) == 2
    for key, value in [
        ("approved", False),
        ("raw_budget", 49),
        ("profile_ids", ["combined"]),
        ("parent_ids", ["bad"]),
        ("qualification_receipts", receipts[:-1]),
    ]:
        with pytest.raises(ValueError):
            validate_release(manifest, {**release, key: value}, path)


def test_prepare_and_native_generation_adapter(
    baseline: dict, tmp_path: Path, monkeypatch: pytest.MonkeyPatch
) -> None:
    import subprocess
    from nyl12_covalent import tail_profile_campaign as campaign

    prepared = tmp_path / "prepared"
    campaign.prepare(Path(baseline["fixture_manifest_path"]), prepared)
    manifest_path = prepared / "manifest.json"
    manifest = json.loads(manifest_path.read_text())
    assert len(manifest["qualification_requests"]) == 8
    release = tmp_path / "release.json"
    release.write_text(
        json.dumps(
            {
                "cuda_visible_devices": "0",
                "seed": 2026113001,
                "profile_ids": list(manifest["profiles"]),
            }
        )
    )
    monkeypatch.setattr(
        campaign,
        "validate_release",
        lambda *args: [baseline["templates"][i] for i in (0, 2)],
    )
    calls = []

    def native_run(argv: list[str], **kwargs: object) -> subprocess.CompletedProcess:
        calls.append(argv)
        if "--out_folder" in argv:
            destination = Path(argv[argv.index("--out_folder") + 1])
            pdb = Path(argv[argv.index("--pdb_path") + 1])
            native = _pdb_sequences(pdb)
            sequence = ":".join(native[c] for c in "ABCDEFGH")
            folder = destination / "seqs"
            folder.mkdir(parents=True)
            (folder / f"{pdb.stem}.fa").write_text(
                "".join(f">sample{i}\n{sequence}\n" for i in range(7))
            )
        return subprocess.CompletedProcess(argv, 0)

    monkeypatch.setattr(campaign.subprocess, "run", native_run)
    output = tmp_path / "generation"
    campaign.generate(manifest_path, release, output)
    acceptance = json.loads((output / "scientific_acceptance.json").read_text())
    assert acceptance["accepted"] and acceptance["raw_count"] == 48
    assert acceptance["unique_count"] == 1
    assert len(calls) == 9
    seeds = [a[a.index("--seed") + 1] for a in calls[1:]]
    assert seeds == ["2026113001", "2026113002"] * 4
    pool = json.loads((output / "deduplicated_pool.json").read_text())
    assert len(pool[0]["profile_ids"]) == 4
    from nyl12_covalent.tail_profile_receipts import write_receipts

    receipts = tmp_path / "receipts"
    write_receipts(manifest_path, output, receipts)
    receipt = json.loads((receipts / "tail_01.json").read_text())
    assert receipt["accepted"]
    assert len(receipt["profile_validation"]) == 4
    assert (
        str((output / "deduplicated_pool.json").resolve()) in receipt["source_sha256"]
    )
    assert (
        str((output / "scientific_acceptance.json").resolve())
        in receipt["source_sha256"]
    )
    verify_hashes(receipt["source_sha256"])
