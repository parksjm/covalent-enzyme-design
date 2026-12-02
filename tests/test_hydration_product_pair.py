"""Fail-closed chemistry, mapping, charge and native-input contracts."""

from __future__ import annotations

from pathlib import Path
from types import SimpleNamespace as NS

import numpy as np
import pytest

from nyl12_covalent.hydration_pair_contracts import (
    PRODUCT,
    SEEDS,
    atom_map,
    atom_mask,
    charge_ledger,
    native_input,
    partition,
)
from nyl12_covalent.hydration_pair_gates import (
    coordinates_gate,
    frame_geometry,
    minimization_energy,
    native_electronic,
)
from nyl12_covalent.hydration_pair_prepare import farthest_sodium


def test_full_product_deletion_is_bijective_and_has_no_leftover_hg1() -> None:
    """Delete precisely the original40-atom product and a separate sodium."""
    assert len(PRODUCT) == 40 and 13917 in PRODUCT
    removed = set(PRODUCT) | {20126}
    mapping = atom_map(104922, removed)
    assert len(mapping) == 104881
    assert not set(mapping).intersection(removed)
    assert set(mapping.values()) == set(range(1, 104882))
    assert mapping[13916] == 13916 and mapping[19916] == 19915
    assert len(set(SEEDS)) == 2


@pytest.mark.parametrize("count,removed", [(0, set()), (5, {0}), (5, {6})])
def test_mapping_rejects_invalid_deletions(count: int, removed: set[int]) -> None:
    with pytest.raises(ValueError, match="deletion"):
        atom_map(count, removed)


def test_masks_use_ranges_and_reject_ambiguous_membership() -> None:
    assert atom_mask([7, 1, 2, 3, 9]) == "@1-3,7,9"
    for bad in ([], [1, 1], [0]):
        with pytest.raises(ValueError, match="indices"):
            atom_mask(bad)


def test_removed_qm_component_is_neutral_and_even_electron() -> None:
    """Nine real atoms C2H6N with one H link form neutral ethylamine26e."""
    numbers = [6, 6, 7, *([1] * 6), 6]
    atoms = [NS(idx=i, atomic_number=z) for i, z in enumerate(numbers)]
    parm = NS(atoms=atoms, bonds=[NS(atom1=atoms[2], atom2=atoms[-1])])
    qm = np.array([True] * 9 + [False])
    # This API audits an overall charge-2 region, hence28e for this fixture.
    evidence = partition(parm, qm, (9, 1, 28))
    assert evidence["electrons"] - 2 == 26
    assert evidence["dftb_valence_electrons"] - 2 == 20
    assert 368 - 26 == 342
    with pytest.raises(ValueError, match="inventory"):
        partition(parm, qm, (9, 2, 28))
    with pytest.raises(ValueError, match="shape"):
        partition(parm, qm[:-1], (9, 1, 28))


def test_charge_correction_and_ledger_location_invariance() -> None:
    """Native global redistribution depends on the summed zeroed ledger only."""
    charges = np.array([0.1, -0.3, 0.4, -0.2, -0.004])
    qm = np.array([True, True, False, False, False])
    links = [[2, 3]]
    primary = charge_ledger(charges, qm, links)
    alternative = charges.copy()
    alternative[0] += 0.407
    alternative[1] -= 0.407
    secondary = charge_ledger(alternative, qm, links)
    assert abs(primary["effective_total_e"]) < 1e-12
    assert primary["raw_carrier_total_e"] == pytest.approx(-0.004)
    np.testing.assert_allclose(
        primary["embedding_charges"], secondary["embedding_charges"], atol=1e-14
    )
    with pytest.raises(ValueError, match="nonneutral"):
        charge_ledger(charges + 0.1, qm, links)
    with pytest.raises(ValueError, match="boundary"):
        charge_ledger(charges, qm, [[1, 2]])
    with pytest.raises(ValueError, match="Invalid carrier"):
        charge_ledger(np.array([np.nan]), np.array([True]), [])


def test_naive_product_and_ion_strip_is_rejected() -> None:
    raw_parent, carrier_product = -0.004004953, -0.593001004
    naive = raw_parent - carrier_product - 1
    corrected = naive + 0.407
    assert abs(naive) > 0.4 and abs(corrected) < 0.01
    with pytest.raises(ValueError, match="nonneutral"):
        charge_ledger(np.array([naive, 0, 0]), np.array([True, False, False]), [])


def test_native_input_changes_only_declared_partition_and_stage() -> None:
    source = Path(
        "qmmm/pa6_flipped_model30/13_deacylation_pilot/hydration_reconnaissance/inputs/source.mdin"
    ).read_text()
    for stage in ("spe", "min", "canary", "heat", "equil", "production"):
        text = native_input(source, "@1-89", "@1-100", stage, SEEDS[0])
        assert "qmcharge=-2" in text and "adjust_q=2" in text
        assert "dftb_telec=0.0" in text and "qmshake=0" in text
        assert "ATOM 1 100" in text and "qmmask='@1-89'" in text
        assert "DISANG" not in text
    assert "irest=0, ntx=1, tempi=300.0" in native_input(
        source, "@1", "@1", "canary", SEEDS[0]
    )
    heat = native_input(source, "@1", "@1", "heat", SEEDS[0])
    assert "tempi=25.0" in heat and "nstlim=2000" in heat
    assert "value1=25.0, value2=300.0" in heat and "nmropt=1" in heat
    for stage, seed in (("unknown", SEEDS[0]), ("equil", -1)):
        with pytest.raises(ValueError, match="Unapproved"):
            native_input(source, "@1", "@1", stage, seed)


def test_sodium_selection_is_periodic_and_far_from_all_solute() -> None:
    atoms = [
        NS(idx=0, residue=NS(name="PRO")),
        NS(idx=1, residue=NS(name="Na+")),
        NS(idx=2, residue=NS(name="Na+")),
    ]
    xyz = np.array([[0, 0, 0], [99, 0, 0], [40, 40, 40]])
    box = np.array([100, 100, 100, 90, 90, 90])
    evidence = farthest_sodium(NS(atoms=atoms), xyz, box)
    assert evidence["parent_atom"] == 3
    with pytest.raises(ValueError, match="Invalid periodic box"):
        farthest_sodium(NS(atoms=atoms), xyz, np.array([100, 100, 100, 90, 0, 90]))
    with pytest.raises(ValueError, match="sufficiently distant"):
        farthest_sodium(NS(atoms=atoms[:2]), xyz[:2], box)
    with pytest.raises(ValueError, match="No explicit sodium"):
        farthest_sodium(NS(atoms=atoms[:1]), xyz[:1], box)


def test_native_electronic_requires_neutrality_and_actual_scc_history() -> None:
    text = """qmcharge = -2
Forcing neutrality...
Sum of MM + QM region is now = -0.000
nlink = 7
QMMM SCC-DFTB: SCC-DFTB for step 0 converged in 20 cycles.
"""
    assert native_electronic(text, 7)["forcing_neutrality"]
    for changed in (
        text.replace("-0.000", "-0.411"),
        text.replace("qmcharge = -2", "qmcharge = -1"),
        text.replace("Forcing neutrality...", "plasma"),
        text.replace("nlink = 7", "nlink = 8"),
        text + "NaN",
        text.replace("converged in 20 cycles.", "unknown"),
    ):
        with pytest.raises(ValueError, match="gate failed"):
            native_electronic(changed, 7)


def test_native_energy_force_parser_and_frozen_boundary() -> None:
    assert minimization_energy(" 0 -1.234E+03 2.0E-1 3.0E+0 CA 20\n") == (-1234, 0.2, 3)
    with pytest.raises(ValueError, match="Missing native"):
        minimization_energy("missing force table")
    xyz = np.array([[0.0, 0, 0], [20.0, 0, 0]])
    box = np.array([100, 100, 100, 90, 90, 90])
    active = np.array([True, False])
    assert coordinates_gate(xyz, xyz, active, box, box)["box_unchanged"]
    changed = xyz.copy()
    changed[1, 0] += 0.01
    with pytest.raises(ValueError, match="Frozen"):
        coordinates_gate(changed, xyz, active, box, box)
    with pytest.raises(ValueError, match="changed box"):
        coordinates_gate(xyz, xyz, active, box * 2, box)


def test_joint_water_gate_requires_same_water_attack_and_base_contact() -> None:
    """A close attacking water must also donate appropriately to a native base."""
    xyz = np.array(
        [
            [0, 5.8, 0],
            [0, 6.8, 0],
            [0, 5.8, 1],
            [-1.3, 0, 0],
            [20, 20, 20],
            [30, 20, 20],
            [40, 20, 20],
            [50, 20, 20],
            [0, 0, 0],
            [1.2, 0, 0],
            [8, 8, 8],
            [-0.776, 2.898, 0],
            [-0.776, 3.898, 0],
            [0.124, 2.898, 0],
        ],
        dtype=float,
    )
    parent = (13905, 13906, 13907, 13916, 14559, 14560, 14578, 14579, 19916, 19917)
    audit = dict(
        state="removed", site={str(value): i + 1 for i, value in enumerate(parent)}
    )
    box = np.array([100, 100, 100, 90, 90, 90])
    waters = np.array([[11, 12, 13]])
    hydrogen = np.array([1, 2, 12, 13])
    heavy = np.array([0, 3, 4, 5, 6, 7, 8, 9, 10, 11])

    def measure(coords: np.ndarray) -> dict:
        return frame_geometry(coords, box, audit, waters, hydrogen, heavy[:-1], heavy)

    assert measure(xyz)["joint_candidates"][0]["base_parent_atom"] == 13905
    far = xyz.copy()
    far[11:] += [10, 10, 10]
    assert not measure(far)["joint_candidates"]
    wrong_orientation = xyz.copy()
    wrong_orientation[12] = xyz[11] + [0, -1, 0]
    wrong_orientation[13] = xyz[11] + [-1, 0, 0]
    assert not measure(wrong_orientation)["joint_candidates"]
    protonated = xyz.copy()
    protonated[1] = xyz[4] + [1, 0, 0]
    with pytest.raises(ValueError, match="Nalpha"):
        measure(protonated)
    bad_water = xyz.copy()
    bad_water[12] += [0, 2, 0]
    with pytest.raises(ValueError, match="water covalent"):
        measure(bad_water)
    clash = xyz.copy()
    clash[10] = xyz[8] + [0, 0, 0.5]
    with pytest.raises(ValueError, match="clash"):
        measure(clash)
