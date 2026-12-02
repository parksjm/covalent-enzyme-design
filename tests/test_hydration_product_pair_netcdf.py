"""Exercise the actual installed SciPy native force/trajectory file interface."""

from __future__ import annotations

from pathlib import Path
from types import SimpleNamespace as NS

import numpy as np
import pytest
from scipy.io import netcdf_file

import nyl12_covalent.hydration_pair_gates as gates


def test_native_scipy_trajectory_and_force_gate(
    tmp_path: Path, monkeypatch: pytest.MonkeyPatch
) -> None:
    """Native variables expose shape, not len; stationary and heating gates differ."""
    xyz = np.zeros((3, 3))
    box = np.array([100.0, 100, 100, 90, 90, 90])
    rst = NS(coordinates=xyz, box=box, vels=xyz)
    monkeypatch.setattr(gates, "Rst7", NS(open=lambda path: rst))
    monkeypatch.setattr(gates, "native_electronic", lambda *args: {})
    monkeypatch.setattr(
        gates, "frame_geometry", lambda *args: dict(joint_candidates=[])
    )
    import parmed.amber.mask

    monkeypatch.setattr(
        parmed.amber.mask,
        "AmberMask",
        lambda *args: NS(Selection=lambda: [True, False, False]),
    )
    atoms = [
        NS(idx=0, atomic_number=8),
        NS(idx=1, atomic_number=1),
        NS(idx=2, atomic_number=1),
    ]
    parm = NS(atoms=atoms, residues=[NS(name="WAT", atoms=atoms)])
    for name, variables in {
        "trajectory.nc": {
            "coordinates": (("frame", "atom", "spatial"), xyz[None]),
            "cell_lengths": (("frame", "spatial"), box[None, :3]),
            "cell_angles": (("frame", "spatial"), box[None, 3:]),
            "time": (("frame",), [5.0]),
        },
        "forces.nc": {"forces": (("frame", "atom", "spatial"), xyz[None])},
    }.items():
        with netcdf_file(tmp_path / name, "w") as nc:
            for dim, size in (("frame", 1), ("atom", 3), ("spatial", 3)):
                nc.createDimension(dim, size)
            for label, (dims, values) in variables.items():
                nc.createVariable(label, "d", dims)[:] = values
    audit = dict(partition=dict(links=[]), qmmask="@1")
    cfg = dict(force_max_kcal_mol_A=500)
    output = tmp_path / "run.mdout"
    output.write_text(
        "NSTEP = 10000 TIME(PS) = 5.000 TEMP(K) = 300.0\nEPtot = -123.0\n"
    )
    result = gates.validate_stage(
        tmp_path,
        tmp_path / "initial.ncrst",
        audit,
        np.array([True, False, False]),
        parm,
        "production",
        cfg,
    )
    assert result["process_accepted"] and len(result["frames"]) == 1
    output.write_text("NSTEP = 2000 TIME(PS) = 1.000 TEMP(K) = 174.0\nEPtot = -123.0\n")
    assert gates.validate_stage(
        tmp_path,
        tmp_path / "initial.ncrst",
        audit,
        np.array([True, False, False]),
        parm,
        "heat",
        cfg,
    )["process_accepted"]
    output.write_text(
        "NSTEP = 10000 TIME(PS) = 5.000 TEMP(K) = 174.0\nEPtot = -123.0\n"
    )
    with pytest.raises(ValueError, match="temperature"):
        gates.validate_stage(
            tmp_path,
            tmp_path / "initial.ncrst",
            audit,
            np.array([True, False, False]),
            parm,
            "production",
            cfg,
        )
