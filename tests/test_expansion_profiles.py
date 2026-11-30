"""Prospective broad design masks fail closed and preserve legacy policies."""

import copy
from pathlib import Path

import pytest

from nyl12_covalent.expansion_profiles import (
    CORE14,
    audit_expansion_sequence,
    build_expansion_profiles,
    validate_expansion_profile,
)
from nyl12_covalent.ligandmpnn_pilot_audit import _pdb_sequences
from nyl12_covalent.prospective_tail_masks import build_profiles
from nyl12_covalent.tail_profile_gates import audit_sequence, native_flags

from tail_profile_test_data import synthetic_baseline


def _changed(native: dict[str, str], position: int) -> str:
    sequence = native["A"] + native["E"]
    changed = sequence[: position - 1] + "V" + sequence[position:]
    return ":".join([changed[:232]] * 4 + [changed[232:]] * 4)


def test_exact_counts_and_legacy_unchanged(tmp_path: Path) -> None:
    baseline = synthetic_baseline(tmp_path)
    before = copy.deepcopy(build_profiles(baseline))
    profiles = build_expansion_profiles(baseline)
    assert profiles["core14"]["counts"]["mutable"] == 314
    assert profiles["combined91"]["counts"]["mutable"] == 237
    assert len(profiles["core14"]["released_interface_precursor_positions"]) == 77
    assert build_profiles(baseline) == before
    for profile in profiles.values():
        validate_expansion_profile(profile, baseline)
        assert profile["production_ready"] is False
        assert profile["generation_launched"] is False


@pytest.mark.parametrize("position", sorted(CORE14))
def test_all_required_identities_remain_fixed(tmp_path: Path, position: int) -> None:
    baseline = synthetic_baseline(tmp_path)
    native = _pdb_sequences(Path(baseline["templates"][0]["pdb"]))
    for profile in build_expansion_profiles(baseline).values():
        with pytest.raises(ValueError, match="profile-protected"):
            audit_expansion_sequence(
                _changed(native, position), native, profile, baseline
            )


def test_interface_release_requires_explicit_validator(tmp_path: Path) -> None:
    baseline = synthetic_baseline(tmp_path)
    native = _pdb_sequences(Path(baseline["templates"][0]["pdb"]))
    profiles = build_expansion_profiles(baseline)
    core = profiles["core14"]
    position = core["released_interface_precursor_positions"][0]
    sequence = _changed(native, position)
    assert (
        audit_expansion_sequence(sequence, native, core, baseline)["mutation_count"]
        == 1
    )
    with pytest.raises(ValueError, match="profile-protected"):
        audit_expansion_sequence(sequence, native, profiles["combined91"], baseline)
    with pytest.raises(KeyError):
        audit_sequence(sequence, native, core, baseline)
    with pytest.raises(KeyError):
        native_flags(baseline, core, baseline["templates"][0], tmp_path)
    flags = native_flags(
        baseline,
        core,
        baseline["templates"][0],
        tmp_path,
        profile_validator=validate_expansion_profile,
    )
    values = dict(zip(flags[::2], flags[1::2], strict=True))
    assert len(values["--symmetry_residues"].split("|")) == 314
    assert values["--symmetry_weights"].split("|") == ["1,0,0,0"] * 314
    assert values["--ligand_mpnn_use_atom_context"] == "1"
    assert values["--ligand_mpnn_use_side_chain_context"] == "1"
    chains = sequence.split(":")
    chains[1] = native["B"]
    with pytest.raises(ValueError, match="ties"):
        audit_expansion_sequence(":".join(chains), native, core, baseline)


@pytest.mark.parametrize(
    "field", ["mask", "tied_positions", "counts", "protected_precursor_positions"]
)
def test_profile_tampering_fails(tmp_path: Path, field: str) -> None:
    baseline = synthetic_baseline(tmp_path)
    profile = build_expansion_profiles(baseline)["core14"]
    profile[field] = {}
    with pytest.raises(ValueError, match="exact prospective"):
        validate_expansion_profile(profile, baseline)
