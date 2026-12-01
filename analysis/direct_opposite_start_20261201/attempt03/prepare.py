"""Prepare six unchanged-Hamiltonian DIRECT opposite-owner checks."""

import hashlib
import json
from pathlib import Path
import re
import shutil

import numpy as np
import parmed
from parmed.amber import Rst7
from parmed.amber.mask import AmberMask
from scipy.io import netcdf_file

from audit_sources import PARENT, ROOT


def sha(path: Path) -> str:
    """Return file SHA256."""
    return hashlib.file_digest(path.open("rb"), "sha256").hexdigest()


def main() -> None:
    """Freeze inputs, source closure and explicit same-method scientific plan."""
    base = Path(__file__).parent.resolve()
    cfg = json.loads((PARENT / "prepared.json").read_text())
    audit = json.loads((base / "source_audit.json").read_text())
    source = base / "source/nyl12_covalent"
    source.mkdir(parents=True)
    for p in (ROOT / "src/nyl12_covalent").glob("*.py"):
        shutil.copyfile(p, source / p.name)
    shutil.copyfile(cfg["topology"], base / "system.prmtop")
    topology = parmed.load_file(str(base / "system.prmtop"))
    active = np.array(list(AmberMask(topology, cfg["active_mask"]).Selected()))
    movable = np.zeros(len(topology.atoms), dtype=bool)
    movable[active] = True
    original = Rst7.open(cfg["windows"][25]["seed"])
    baseline = original.coordinates.reshape(-1, 3)
    qm_mask = re.search(
        "qmmask='([^']+)'",
        (PARENT / "window_026/03_production_block_10_5ps/run.mdin").read_text(),
    )[1]
    qm_ids = [i + 1 for i in AmberMask(topology, qm_mask).Selected()]
    assert len(active) == 4165 and len(qm_ids) == 98
    rows = []
    for index, row in enumerate(audit):
        stage = Path(row["stage"])
        folder = base / row["label"]
        folder.mkdir()
        with netcdf_file(str(stage / "trajectory.nc"), "r", mmap=True) as nc:
            xyz = np.array(nc.variables["coordinates"][row["frame"] - 1], dtype=float)
            box = np.r_[
                nc.variables["cell_lengths"][row["frame"] - 1],
                nc.variables["cell_angles"][row["frame"] - 1],
            ]
        # NetCDF coordinates have float32 precision; preserve every source value.
        assert np.max(np.abs(xyz[~movable] - baseline[~movable])) < 0.00002
        seed = Rst7(natom=len(xyz))
        seed.coordinates = xyz
        seed.box = box
        seed.write(str(folder / "seed.rst7"), netcdf=True)
        source_text = (
            (stage / "run.mdin").read_text().replace("&qmmm", "&qmmm\n verbosity=1,")
        )
        target = cfg["windows"][row["target"] - 1]
        restraint = (
            PARENT / target["label"] / "03_production_block_10_5ps/umbrella.RST"
        ).read_text()
        for number, (label, steps) in enumerate(
            [
                ("00_canary", 100),
                ("01_equilibration", 10000),
                ("02_production_5ps", 10000),
                ("03_production_10ps", 10000),
                ("04_production_15ps", 10000),
            ]
        ):
            out = folder / label
            out.mkdir()
            text = re.sub(r"\bnstlim=\d+", f"nstlim={steps}", source_text)
            text = re.sub(r"\big=\d+", f"ig={202912010 + index * 100 + number}", text)
            if number == 0:
                text = text.replace("irest=1, ntx=5", "irest=0, ntx=1")
                text = text.replace("temp0=300.0", "temp0=300.0, tempi=300.0")
                text = text.replace("ntpr=100, ntwx=100", "ntpr=10, ntwx=10")
            (out / "run.mdin").write_text(text)
            (out / "umbrella.RST").write_text(restraint)
        row.update(
            bias=target["bias"],
            source_sha256={
                str(stage / p): sha(stage / p)
                for p in [
                    "acceptance.json",
                    "process.json",
                    "trajectory.nc",
                    "run.mdin",
                ]
            },
        )
        rows.append(row)
    cfg.update(
        windows=rows,
        parent_prepared=str(PARENT / "prepared.json"),
        parent_prepared_sha256=sha(PARENT / "prepared.json"),
        topology=str(base / "system.prmtop"),
        output=str(base),
        qm_ids=qm_ids,
        workers=6,
        method="DFTB3",
        qmcharge=-2,
        canary_steps=100,
        preparation_excluded_ps=5.05,
        production_ps=15,
        production_discard_once_ps=5,
        elapsed_limit_hours=48,
        scientific_acceptance=False,
        sampling_converged=False,
        hypothesis="At fixed existing q_acyl/q_H centers, native OG/Nleave/Nalpha starts test unresolved proton-partition hysteresis; q_act/q_del remain unbiased.",
        initialization="Exact accepted native float32 frame coordinates, fresh independent300K velocities; no manual proton movement",
        pooling="Forbidden until actual physical Hamiltonian and69-state cross-bias export gates pass; no automatic pooled PMF",
    )
    (base / "prepared.json").write_text(json.dumps(cfg, indent=2) + "\n")
    files = [
        p
        for p in base.rglob("*")
        if p.is_file() and "__pycache__" not in p.parts and p.name != "manifest.json"
    ]
    (base / "manifest.json").write_text(
        json.dumps({str(p.relative_to(base)): sha(p) for p in files}, indent=2) + "\n"
    )
    print("prepared", base, "files", len(files), "atoms", len(topology.atoms))


if __name__ == "__main__":
    main()
