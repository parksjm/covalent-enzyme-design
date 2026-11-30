"""Bounded exploratory mask safeguards."""

import json
from pathlib import Path

import pytest

from nyl12_covalent.design_sequence_recovery import mapped_positions
from nyl12_covalent.prospective_tail_masks import build_profiles, main

BASELINE = Path(
    "design/nyl12_relay_ts_ensemble_20261126/"
    "three_state_generation_20261129/manifest.json"
)


@pytest.mark.parametrize(
    "name,added",
    [
        ("control101", set()),
        ("tail_only", set(range(221, 230))),
        ("L235_only", {235}),
        ("combined", {*range(221, 230), 235}),
    ],
)
def test_exact_releases_and_four_copy_ties(name: str, added: set[int]) -> None:
    manifest = json.loads(BASELINE.read_text())
    baseline = mapped_positions(manifest["mask"])
    profile = build_profiles(manifest)[name]
    mutable = mapped_positions(profile["mask"])
    assert mutable - baseline == added
    assert baseline <= mutable
    assert len(mutable) == 227 + len(added)
    assert profile["counts"]["fixed"] == 101 - len(added)
    assert not mutable & {113, 156, 186, *range(230, 235), *range(272, 277)}
    expected = [
        [f"{chain}{p}" for chain in chains]
        for family, chains in [("alpha", "ABCD"), ("beta", "EFGH")]
        for p in profile["mask"][family]
    ]
    assert profile["tied_positions"] == expected
    assert profile["redesigned_residues"].split() == [
        p for group in expected for p in group
    ]
    assert not profile["legacy_validation_updated"]
    assert not profile["production_ready"]
    assert not profile["generation_launched"]


def test_invalid_baseline_rejected() -> None:
    manifest = json.loads(BASELINE.read_text())
    manifest["mask"]["alpha"].append(156)
    with pytest.raises(ValueError, match="101-fixed"):
        build_profiles(manifest)
    manifest["mask"]["alpha"].remove(2)
    with pytest.raises(ValueError, match="101-fixed"):
        build_profiles(manifest)


def test_cli_hashes_and_no_overwrite(tmp_path: Path) -> None:
    review = tmp_path / "review.md"
    review.write_text("Exploratory only")
    output = tmp_path / "profiles"
    args = [
        "--manifest",
        str(BASELINE),
        "--review",
        str(review),
        "--output",
        str(output),
    ]
    main(args)
    index = json.loads((output / "manifest.json").read_text())
    assert set(index["profiles"]) == {
        "control101",
        "tail_only",
        "L235_only",
        "combined",
    }
    assert len(index["source_sha256"]) == 4
    assert all(len(value) == 64 for value in index["source_sha256"].values())
    assert (
        json.loads((output / "combined.json").read_text())["counts"]["mutable"] == 237
    )
    with pytest.raises(FileExistsError):
        main(args)
