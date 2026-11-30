"""Scientific adapter tests with explicit token geometry and PAE semantics."""

from types import SimpleNamespace

import numpy as np
import pandas as pd
import pytest
from ipsae.contacts import prepare_geometry

from score_helpers import contacts, directions, parity


def model() -> SimpleNamespace:
    """Return a two-protein two-atom ligand synthetic native model."""
    tokens = pd.DataFrame(
        [
            dict(
                chain=c,
                type=t,
                unit_key=str(i),
                frame_valid=True,
                resnum="1",
                resname=r,
                atom_name=a,
                token_id=i + 1,
            )
            for i, (c, t, r, a) in enumerate(
                [
                    ("X", "prot", "ALA", "CA"),
                    ("Y", "prot", "GLY", "CA"),
                    ("M", "lig", "LIG", "C1"),
                    ("M", "lig", "LIG", "O1"),
                ]
            )
        ]
    )
    pae = np.full((4, 4), 20.0)
    pae[0, 2:] = [1.0, 9.0]
    pae[1, 2:] = [3.0, 3.0]
    return SimpleNamespace(tokens=tokens, pae=pae)


def test_whole_ligand_coherent_union_frame() -> None:
    """Require one common frame, all ligand atoms and unchanged reverse cutoff."""
    data = model()
    row = directions(data, ["X", "Y"], "M")
    expected = np.mean(1 / (1 + (np.array([1.0, 9.0]) / 2.0) ** 2))
    assert row["score_12"] == pytest.approx(expected)
    assert row["best_token_12"] == "X/ALA:1:CA"
    assert row["n0_12"] == 2
    assert row["d0_12"] == 2.0
    assert row["n0_21"] == 0
    assert row["score_21"] == 0.0
    assert row["protein_n_frames"] == 2
    assert row["protein_object_key"] == ["X+Y", "ProteinUnion"]
    assert directions(data, ["X"], "M")["score_12"] == row["score_12"]
    assert directions(data, [], "M") == {
        "score_status": "undefined_empty_contact_group"
    }


def test_inclusive_contact_membership() -> None:
    """Include the exact five-Angstrom boundary and count whole contact sets."""
    atoms = pd.DataFrame(
        [
            dict(chain=c, x=x, y=0.0, z=0.0, element="C", unit_key=c)
            for c, x in [("X", 0.0), ("M", 5.0), ("Z", 20.0)]
        ]
    )
    geometry = prepare_geometry(atoms)
    row = contacts(geometry, "X", "M")
    assert row["min_heavy_distance_A"] == 5.0
    assert row["contact_5A"] is True
    assert (
        row["protein_residues_5A"]
        == row["ligand_atoms_5A"]
        == row["atom_pairs_5A"]
        == 1
    )
    assert contacts(geometry, "Z", "M")["contact_8A"] is False


def test_parity_uses_full_object_identity() -> None:
    """Retain same chain label with distinct molecule identities; reject changes."""
    actual = pd.DataFrame(
        [
            dict(
                chn1="X",
                mol1="selection",
                chn2="M",
                mol2="LIG",
                ipsae12=0.1,
                ipsae21=None,
            )
        ]
    )
    rows = [
        {
            "raw": dict(
                chn1="X",
                mol1="selection",
                chn2="M",
                mol2="LIG",
                ipsae12="0.100000",
                ipsae21="NA",
            )
        }
    ]
    assert parity(actual, rows) == 2
    rows[0]["raw"]["ipsae12"] = "0.2"
    with pytest.raises(AssertionError):
        parity(actual, rows)
