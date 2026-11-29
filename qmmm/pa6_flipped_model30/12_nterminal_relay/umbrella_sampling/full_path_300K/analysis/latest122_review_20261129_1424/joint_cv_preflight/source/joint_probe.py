"""Bounded native three-CV energy/full-force parity; exactly zero MD steps."""

from __future__ import annotations

import json
import logging
import os
from pathlib import Path
import re
import subprocess

import numpy as np
from parmed.amber import Rst7

from native_bias_probe import cartesian_gradient, digest, read_evaluation, render_input
from nyl12_covalent.relay_umbrella_cv import (
    FEATURES,
    RelayBiasWindow,
    cross_bias_energies,
    raw_features,
)

HERE = Path(__file__).resolve().parent.parent
CAMPAIGN = HERE.parents[2]
ENGINE = Path("/data/jpc/code/ambertools26/venv/bin/sander")
NAMES = ("q_acyl", "q_act", "q_del")
CENTERS = (-0.5, 0.0, -1.15)
COEFFICIENTS = (25.0, 50.0, 25.0)
PAIRS = (
    RelayBiasWindow(("q_acyl", "q_act"), (-0.5, 0.0), (25.0, 25.0)),
    RelayBiasWindow(("q_act", "q_del"), (0.0, -1.15), (25.0, 25.0)),
)
LOG = logging.getLogger(__name__)


def save(path: Path, value: object) -> None:
    """Write strict finite JSON."""
    path.write_text(json.dumps(value, indent=2, allow_nan=False) + "\n")


def restraint_text() -> str:
    """Render three unique native records without changing pair validation."""
    return "".join(
        FEATURES[n].amber_restraint(c, k)
        for n, c, k in zip(NAMES, CENTERS, COEFFICIENTS, strict=True)
    )


def zero_restraints(text: str) -> str:
    """Zero all six rk2/rk3 coefficients and reject an unexpected record count."""
    text, count = re.subn(r"\brk([23])\s*=\s*[^,\s]+", r"rk\1=0", text)
    if count != 6:
        raise ValueError(f"Expected six native force coefficients; found {count}")
    return text


def expected(xyz: np.ndarray, box: np.ndarray) -> tuple[float, np.ndarray]:
    """Return independent sums of two already validated legal pair biases."""
    raw = raw_features(xyz, box)
    energy = float(cross_bias_energies({k: [v] for k, v in raw.items()}, PAIRS).sum())
    gradient = sum((cartesian_gradient(xyz, p) for p in PAIRS), np.zeros_like(xyz))
    return energy, gradient


def evaluate_rst(
    folder: Path, source: str, seed: Rst7, topology: Path, text: str
) -> dict:
    """Evaluate supplied RST text with native Sander at exactly zero steps."""
    folder.mkdir()
    xyz = np.asarray(seed.coordinates, dtype=float).reshape(-1, 3)
    restart = Rst7(natom=len(xyz))
    restart.coordinates = xyz.copy()
    restart.vels = np.asarray(seed.vels).copy()
    restart.box = np.asarray(seed.box).copy()
    restart.write(str(folder / "input.ncrst"), netcdf=True)
    (folder / "topology.prmtop").symlink_to(topology)
    (folder / "run.mdin").write_text(render_input(source))
    (folder / "umbrella.RST").write_text(text)
    filenames = [
        "run.mdin",
        "topology.prmtop",
        "input.ncrst",
        "run.mdout",
        "restart.ncrst",
        "coordinates.nc",
        "forces.nc",
        "mdinfo",
    ]
    if any(len(x.encode()) >= 256 for x in filenames):
        raise ValueError("Amber filename length limit")
    command = [
        "nice",
        "-n",
        "5",
        str(ENGINE),
        "-O",
        "-i",
        filenames[0],
        "-p",
        filenames[1],
        "-c",
        filenames[2],
        "-o",
        filenames[3],
        "-r",
        filenames[4],
        "-x",
        filenames[5],
        "-frc",
        filenames[6],
        "-inf",
        filenames[7],
    ]
    LOG.info("Native zero-step call: %s", folder.name)
    with (folder / "engine.log").open("w") as log:
        process = subprocess.run(
            command, cwd=folder, stdout=log, stderr=log, check=False
        )
    save(
        folder / "process.json",
        dict(
            command=command,
            exit_status=process.returncode,
            integration_steps=0,
            inputs_sha256={
                n: digest(folder / n)
                for n in ("input.ncrst", "run.mdin", "umbrella.RST")
            },
        ),
    )
    if process.returncode:
        raise RuntimeError(f"Native zero-step evaluation failed: {folder}")
    return read_evaluation(folder, len(xyz))


def run() -> None:
    """Evaluate both accepted opposite-owner seeds and require independent parity."""
    topology = CAMPAIGN / "inputs/system.prmtop"
    if not topology.is_file():
        raise FileNotFoundError(topology)
    rows = []
    outputs = HERE / "native_evaluations_attempt02"
    outputs.mkdir(exist_ok=False)
    for label in ("original", "late"):
        inputs = HERE / "inputs" / label
        restart = inputs / "restart.ncrst"
        acceptance = json.loads((inputs / "analysis_acceptance.json").read_text())
        native_key = next(
            k
            for k in acceptance["native_artifacts_sha256"]
            if k.endswith("/restart.ncrst")
        )
        if (
            not acceptance["accepted"]
            or digest(restart) != acceptance["native_artifacts_sha256"][native_key]
        ):
            raise ValueError("Seed is not the exact accepted native restart")
        seed = Rst7.open(str(restart))
        xyz = np.asarray(seed.coordinates, dtype=float).reshape(-1, 3)
        box = np.asarray(seed.box)
        raw = raw_features(xyz, box)
        for k, v in raw_features(xyz).items():
            if abs(v - raw[k]) > 1e-7:
                raise ValueError("Periodic/nonperiodic gradient geometry mismatch")
        donor_ids = (13905, 13916, 19929)
        proton_donor = {}
        for hydrogen in (13917, 13906, 13907):
            distances = [
                float(np.linalg.norm(xyz[hydrogen - 1] - xyz[d - 1])) for d in donor_ids
            ]
            proton_donor[str(hydrogen)] = {
                "nearest_donor": donor_ids[int(np.argmin(distances))],
                "distances_A": dict(zip(map(str, donor_ids), distances, strict=True)),
            }
        if proton_donor["13917"]["nearest_donor"] != (
            13905 if label == "original" else 13916
        ):
            raise ValueError(
                "Actual restart HG1 owner differs from declared opposite-start state"
            )
        if any(proton_donor[str(h)]["nearest_donor"] != 13905 for h in (13906, 13907)):
            raise ValueError("N-terminal H1/H2 inventory changed")
        energy, gradient = expected(xyz, box)
        values = []
        for biased in (False, True):
            text = restraint_text() if biased else zero_restraints(restraint_text())
            values.append(
                evaluate_rst(
                    outputs / f"{label}_{'biased' if biased else 'zero'}",
                    (inputs / "run.mdin").read_text(),
                    seed,
                    topology,
                    text,
                )
            )
        native_energy = values[1]["energy"] - values[0]["energy"]
        native_gradient = -(values[1]["forces"] - values[0]["forces"])
        de = abs(native_energy - energy)
        dg = float(np.max(abs(native_gradient - gradient)))
        np.savez_compressed(
            outputs / f"{label}_gradient_comparison.npz",
            predicted=gradient,
            native=native_gradient,
            zero_forces=values[0]["forces"],
            biased_forces=values[1]["forces"],
        )
        rows.append(
            dict(
                label=label,
                raw_features_A=raw,
                proton_inventory=proton_donor,
                expected_energy_kcal_mol=energy,
                native_energy_kcal_mol=native_energy,
                energy_error_kcal_mol=de,
                gradient_max_error_kcal_mol_A=dg,
                passed=bool(de < 0.00011 and dg < 0.003),
            )
        )
        save(HERE / "partial_results.json", rows)
        LOG.info("Parity %s: energy error %.8g; gradient error %.8g", label, de, dg)
    passed = all(x["passed"] for x in rows)
    save(
        HERE / "acceptance.json",
        dict(
            passed=passed,
            rows=rows,
            integration_steps=0,
            native_evaluations=4,
            centers_A=CENTERS,
            coefficients_no_half=COEFFICIENTS,
            independent_reference="sum of two valid2CVbias energies andCartesian gradients",
            tolerances=dict(energy_kcal_mol=0.00011, gradient_kcal_mol_A=0.003),
            production_loader_qualified=False,
            sampling_converged=False,
            input_sha256={
                str(p): digest(p) for p in [ENGINE, topology, Path(__file__)]
            },
            environment={
                k: os.environ.get(k)
                for k in (
                    "AMBERHOME",
                    "OMP_NUM_THREADS",
                    "OPENBLAS_NUM_THREADS",
                    "LD_LIBRARY_PATH",
                )
            },
        ),
    )
    if not passed:
        raise ValueError("Native three-CV parity failed; retain all artifacts")


if __name__ == "__main__":
    logging.basicConfig(level=logging.INFO)
    run()
