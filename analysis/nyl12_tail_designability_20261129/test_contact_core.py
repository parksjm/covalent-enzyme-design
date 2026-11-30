"""Meaningful geometry/mapping validation for the contact audit."""

from __future__ import annotations

import sys
from pathlib import Path
from types import SimpleNamespace

import numpy as np
import pytest

sys.path.insert(0, str(Path(__file__).resolve().parent))
from contact_core import canonical_residues, hydrogen_bond, ligand_groups  # noqa: E402


def test_hbond_periodic_and_angular_gates() -> None:
    """A boundary-spanning bond is retained; bent/long alternatives fail."""
    box = np.array([10, 10, 10, 90, 90, 90], dtype=float)
    d, h, a = np.array([9.0, 0, 0]), np.array([0.0, 0, 0]), np.array([1.5, 0, 0])
    assert hydrogen_bond(d, h, a, box)
    assert not hydrogen_bond(d, h, a, None)
    assert not hydrogen_bond(d, h, np.array([0.0, 1.5, 0]), box)
    assert not hydrogen_bond(d, h, np.array([3.0, 0, 0]), box)
    with pytest.raises(ValueError, match="Zero-length"):
        hydrogen_bond(d, d, a, box)


def test_canonical_mapping_rejects_wrong_length() -> None:
    """A truncated protein must fail before generating contact statistics."""
    with pytest.raises(ValueError, match="Invalid chain length"):
        canonical_residues(SimpleNamespace(residues=[]), "A" * 328, True)


def test_ligand_incomplete_rejected() -> None:
    """A partial ligand must not masquerade as a full L4 substrate."""
    universe = SimpleNamespace(select_atoms=lambda _: SimpleNamespace(residues=[]))
    with pytest.raises(ValueError, match="Unexpected ligand residue count"):
        ligand_groups(universe)


def test_real_native_static_and_md_mapping() -> None:
    """Validate real all-copy sequence, four-ligand mapping and per-frame PBC."""
    import json
    import MDAnalysis as mda
    from run_audit import collect, summarize

    config = json.loads((Path(__file__).parent / "inputs.json").read_text())
    path = next(iter(config["static"].values()))
    rows, geometry, metadata = collect(
        mda.Universe(path), config["expected_sequence"], "test_static", False, [0]
    )
    assert len(rows) == 60 and len(geometry) == 4
    assert metadata["ligand_count"] == 1
    contacts = {r["canonical_residue"]: r for r in rows if r["site"] == "AE"}
    assert contacts[226]["minimum_A"] < 4
    assert contacts[227]["minimum_A"] < 4
    universe = mda.Universe(config["topology"], config["trajectories"][0])
    rows, geometry, metadata = collect(
        universe, config["expected_sequence"], "test_md", True, [0]
    )
    assert metadata["ligand_count"] == 4
    assert sorted(metadata["site_ligand_assignment"]) == [0, 1, 2, 3]
    assert all(r["hbond"] is not None for r in rows)
    summary = summarize(rows)
    assert len(summary) == 60
    assert all(r["n_frames"] == 1 for r in summary)
    assert all(r["fraction_le_4A"] in (0, 1) for r in summary)


def test_digest_and_csv(tmp_path: Path) -> None:
    """Check immutable input hash identity and refusal to overwrite output."""
    from run_audit import digest, write_csv

    source = tmp_path / "source"
    source.write_text("known input")
    record = digest(source)
    assert record["size"] == 11
    assert len(record["sha256"]) == 64
    out = tmp_path / "table.csv"
    write_csv(out, [{"x": 1}])
    assert out.read_text() == "x\n1\n"
    with pytest.raises(FileExistsError):
        write_csv(out, [{"x": 2}])


def test_all_three_amides_excludes_terminal_carboxyl() -> None:
    """Nearest reactive amide may be noncentral; terminal acid is excluded."""
    import json
    import MDAnalysis as mda
    from register_audit import amide_distances

    config = json.loads((Path(__file__).parent / "inputs.json").read_text())
    universe = mda.Universe(next(iter(config["static"].values())))
    group = ligand_groups(universe)[0]
    central = group.residues[1].atoms.select_atoms("name C").positions[0]
    distances = amide_distances(central, group, None)
    assert distances.shape == (3,) and distances[1] == 0
    first = group.residues[0].atoms.select_atoms("name C").positions[0]
    assert np.argmin(amide_distances(first, group, None)) == 0


def test_bound_conditioned_denominators() -> None:
    """Dissociated observations change all-frame occupancy, not bound subset."""
    from aggregate_contacts import aggregate

    common = {
        "protein_atom": "CD1",
        "closest_part": "sidechain",
        "ligand_atom": "3:P6I:O",
        "backbone_minimum_A": "8",
        "sidechain_minimum_A": "3.2",
    }
    rows = [
        {**common, "minimum_A": "3.2", "nearest_amide_d1_A": "3.4", "hbond": "True"},
        {**common, "minimum_A": "8", "nearest_amide_d1_A": "9", "hbond": "False"},
    ]
    result = aggregate(rows)
    assert result["all_n"] == 2 and result["bound4A_n"] == 1
    assert result["all_fraction_le_4A"] == 0.5
    assert result["bound4A_fraction_le_4A"] == 1
    assert result["bound4A_hbond_fraction"] == 1
    assert result["all_fraction_lt_2A"] == 0
    for row in rows:
        row["nearest_amide_d1_A"] = "9"
    assert aggregate(rows)["bound4A_fraction_le_4A"] is None
