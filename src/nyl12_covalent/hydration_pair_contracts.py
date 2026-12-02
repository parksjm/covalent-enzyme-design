"""Scientific contracts for the bounded retained/removed product comparison."""

from __future__ import annotations

import re
from typing import Any

import numpy as np

from .neb_umbrella_inputs import active_group_cards, audited_qmmm_block

PRODUCT = frozenset({13917, *range(19929, 19968)})
SEEDS = (2026120101, 2026120102)


def atom_mask(indices: list[int]) -> str:
    """Encode unique positive one-based indices as compact Amber ranges."""
    values = sorted(indices)
    if not values or values[0] < 1 or len(set(values)) != len(values):
        raise ValueError("Invalid atom indices")
    groups: list[str] = []
    start = previous = values[0]
    for value in [*values[1:], values[-1] + 2]:
        if value != previous + 1:
            groups.append(str(start) if start == previous else f"{start}-{previous}")
            start = value
        previous = value
    return "@" + ",".join(groups)


def atom_map(count: int, removed: set[int]) -> dict[int, int]:
    """Map surviving parent atom IDs bijectively to child atom IDs."""
    if count <= 0 or any(value < 1 or value > count for value in removed):
        raise ValueError("Invalid deletion map")
    return {
        parent: child
        for child, parent in enumerate(
            (value for value in range(1, count + 1) if value not in removed), 1
        )
    }


def partition(parm: Any, qm: np.ndarray, expected: tuple[int, int, int]) -> dict:
    """Validate real atom, hydrogen-link and closed-shell electron inventories."""
    if qm.shape != (len(parm.atoms),):
        raise ValueError("QM selection shape changed")
    links = [
        [b.atom1.idx + 1, b.atom2.idx + 1]
        for b in parm.bonds
        if bool(qm[b.atom1.idx]) != bool(qm[b.atom2.idx])
    ]
    nuclear = sum(a.atomic_number for a, selected in zip(parm.atoms, qm) if selected)
    electrons = nuclear + len(links) + 2
    actual = (int(qm.sum()), len(links), electrons)
    if actual != expected or electrons % 2:
        raise ValueError(f"QM/link/electron inventory changed: {actual}")
    valence = (
        sum(
            {1: 1, 6: 4, 7: 5, 8: 6}[a.atomic_number]
            for a, selected in zip(parm.atoms, qm)
            if selected
        )
        + len(links)
        + 2
    )
    return dict(
        real_atoms=actual[0],
        links=links,
        electrons=electrons,
        electron_convention="formal_all_electron_inventory",
        formal_all_electron_inventory=electrons,
        dftb_valence_electrons=valence,
        qmcharge=-2,
    )


def charge_ledger(charges: np.ndarray, qm: np.ndarray, links: list[list[int]]) -> dict:
    """Reproduce native check_neutral then adjust_q=2 and charge zeroing.

    The raw carrier sum is bookkeeping, not a quantum fragment charge.
    Native check_neutral neutralizes a raw residual of at most 0.01 e;
    adjust_q=2 then distributes the QM-plus-MM-link replacement correction.
    """
    if not np.isfinite(charges).all() or charges.shape != qm.shape:
        raise ValueError("Invalid carrier charges")
    raw = float(charges.sum())
    if abs(raw) > 0.01:
        raise ValueError(f"Fractional or nonneutral native system charge: {raw}")
    corrected = charges - raw / len(charges)
    zeroed = qm.copy()
    for first, second in links:
        if bool(qm[first - 1]) == bool(qm[second - 1]):
            raise ValueError("Invalid link boundary")
        zeroed[first - 1] = zeroed[second - 1] = True
    correction = (float(corrected[zeroed].sum()) + 2) / int((~zeroed).sum())
    embedding = corrected[~zeroed] + correction
    effective = float(embedding.sum() - 2)
    if abs(effective) > 1e-8:
        raise ValueError("Native effective charge conservation failed")
    return dict(
        raw_carrier_total_e=raw,
        check_neutral_shift_per_atom_e=-raw / len(charges),
        zeroed_carrier_sum_e=float(corrected[zeroed].sum()),
        adjust_q2_shift_per_mm_atom_e=correction,
        effective_total_e=effective,
        embedding_charges=embedding,
    )


def native_input(
    source: str, qm_mask: str, active_mask: str, stage: str, seed: int
) -> str:
    """Preserve the qualified Hamiltonian and thermostat with explicit stages."""
    if (
        stage not in {"spe", "min", "canary", "heat", "equil", "production"}
        or type(seed) is not int
        or not 0 < seed <= 2147483647
    ):
        raise ValueError("Unapproved stage or seed")
    block = audited_qmmm_block(source)
    block, count = re.subn(r"qmmask='[^']+'", f"qmmask='{qm_mask}'", block)
    if count != 1:
        raise ValueError("Missing unique original QM mask")
    if stage in {"spe", "min"}:
        controls = f"imin=1, maxcyc={0 if stage == 'spe' else 100}, ncyc=25, drms=0.1"
    else:
        if stage in {"canary", "heat"}:
            start = f"irest=0, ntx=1, tempi={25.0 if stage == 'heat' else 300.0}"
        else:
            start = "irest=1, ntx=5"
        steps = {"canary": 100, "heat": 2000, "equil": 10000, "production": 10000}[
            stage
        ]
        controls = f"imin=0, {start}, nstlim={steps}, dt=0.0005"
    ramp = (
        "&wt type='TEMP0', istep1=0, istep2=2000, value1=25.0, value2=300.0 /\n&wt type='END' /\n"
        if stage == "heat"
        else ""
    )
    return f"""Matched product hydration: {stage}; all waters MM; no reaction bias
&cntrl
 {controls},
 ntb=1, ntp=0, igb=0, cut=10.0, iwrap=0,
 ntt=3, gamma_ln=2.0, temp0=300.0, ig={seed},
 ntc=1, ntf=1, ifqnt=1, jfastw=4, ntr=0, nmropt={int(stage == "heat")},
 ibelly=1, bellymask='', ntpr=100, ntwx=100, ntwr=500,
 ntwf=100, ioutfm=1, ntxo=2,
/
{block}
{active_group_cards(active_mask)}{ramp}"""
