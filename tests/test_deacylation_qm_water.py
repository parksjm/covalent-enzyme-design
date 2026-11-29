"""Neutral-water promotion tests with real bonded ParmEd topology objects."""

from __future__ import annotations

from copy import deepcopy

import parmed
import pytest

from nyl12_covalent.deacylation_qm_water import (
    model_inputs,
    native_command,
    promote_water,
)


@pytest.fixture
def topology() -> parmed.Structure:
    """Create a QM nitrogen with one cap boundary and an intact neutral water."""
    top = parmed.Structure()
    for name, number, charge, residue, index in [
        ("N", 7, 0, "GLY", 1),
        ("C", 6, 0, "ALA", 2),
        ("O", 8, -0.834, "WAT", 3),
        ("H1", 1, 0.417, "WAT", 3),
        ("H2", 1, 0.417, "WAT", 3),
    ]:
        top.add_atom(
            parmed.Atom(name=name, atomic_number=number, charge=charge), residue, index
        )
    for first, second in [(0, 1), (2, 3), (2, 4)]:
        top.bonds.append(parmed.Bond(top.atoms[first], top.atoms[second]))
    return top


def test_whole_water_preserves_inventory_charge_cuts_and_adds_ten_electrons(
    topology: parmed.Structure,
) -> None:
    """Promotion adds three QM atoms and ten electrons without editing the topology."""
    before = [(a.idx, a.name, a.charge, a.atomic_number) for a in topology.atoms]
    result = promote_water(topology, "@1", "@1-5", 3)
    assert result["new"]["real_atom_count"] == result["old"]["real_atom_count"] + 3
    assert result["new"]["electron_count"] == result["old"]["electron_count"] + 10
    assert result["new"]["formal_charge"] == result["old"]["formal_charge"] == -2
    assert result["link_bonds_1based"] == [[1, 2]]
    assert result["qm_mask"] == "@1,3-5"
    assert result["all_hydrogen_count"] == 2
    assert result["full_topology_partial_charge"] == pytest.approx(0)
    assert [
        (a.idx, a.name, a.charge, a.atomic_number) for a in topology.atoms
    ] == before


@pytest.mark.parametrize(
    "mode",
    [
        "charged",
        "inactive",
        "partial_qm",
        "external_bond",
        "wrong_residue",
        "bad_index",
        "missing_H",
    ],
)
def test_invalid_water_states_fail(topology: parmed.Structure, mode: str) -> None:
    """Never repair invalid water inventories or membership silently."""
    top = deepcopy(topology)
    mask, active, residue = "@1", "@1-5", 3
    if mode == "charged":
        top.atoms[2].charge += 1
    elif mode == "inactive":
        active = "@1-4"
    elif mode == "partial_qm":
        mask = "@1,3"
    elif mode == "external_bond":
        top.bonds.append(parmed.Bond(top.atoms[2], top.atoms[1]))
    elif mode == "wrong_residue":
        top.residues[2].name = "LIG"
    elif mode == "bad_index":
        residue = 10
    elif mode == "missing_H":
        top.atoms[4].atomic_number = 6
    with pytest.raises(ValueError):
        promote_water(top, mask, active, residue)


def source_input() -> str:
    """Provide explicitly declared accepted protocol fields for parser tests."""
    return """source
&cntrl
 imin=1, ntmin=5, maxcyc=20000, ntr=0, nmropt=0,
/
&qmmm
 qmmask='@1-98', qmcharge=-2, qm_theory='DFTB3', dftb_telec=0,
/
&dlfind
 optalg='LBFGS', maxcycle=20000, active='@1-101', tol=1.d-5,
/
"""


def test_inputs_preserve_method_region_and_finite_optimizer_budget() -> None:
    """Probe does zero optimization cycles; proposed LBFGS remains bounded."""
    probe, proposed = model_inputs(source_input(), "@1-101")
    assert "maxcyc=0," in probe and "ibelly=1" in probe
    assert "ATOM 1 101" in probe
    assert "maxcycle=40000" in proposed and "maxcyc=40000" in proposed
    assert "tol=1.d-5" in proposed
    for text in (probe, proposed):
        assert "qmmask='@1-101'" in text and "qmcharge=-2" in text
        assert "qmshake=0" in text and "DFTB3" in text


@pytest.mark.parametrize(
    "old,new",
    [
        ("qmcharge=-2", "qmcharge=-1"),
        ("ntmin=5", "ntmin=1"),
        ("optalg='LBFGS'", "optalg='CG'"),
        ("maxcyc=20000", "maxcyc =20000"),
        ("qmmask='@1-98'", 'qmmask="@1-98"'),
    ],
)
def test_unexpected_protocols_fail(old: str, new: str) -> None:
    """Input changes require explicit new qualification instead of a fallback."""
    with pytest.raises(ValueError):
        model_inputs(source_input().replace(old, new), "@1-101")


@pytest.mark.parametrize("filename", ["../probe.mdin", "/tmp/probe.mdin", "a" * 256])
def test_native_filenames_reject_absolute_paths_and_truncation(filename: str) -> None:
    """Long work directories never enter native filename arguments."""
    with pytest.raises(ValueError):
        native_command(filename)


def test_native_command_uses_relative_short_filenames() -> None:
    """Explicit cwd and local aliases avoid PMEMD/Sander path truncation."""
    command = native_command("probe.mdin")
    assert command[0] == "-O"
    assert all("/" not in word and len(word) < 256 for word in command)
