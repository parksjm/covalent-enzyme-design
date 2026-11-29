"""Qualify a direct-delivery restraint with zero native integration steps."""

from __future__ import annotations

import argparse
import hashlib
import json
import logging
import os
from pathlib import Path
import re
import subprocess

import numpy as np
from parmed.amber import Rst7
from scipy.io import netcdf_file

from nyl12_covalent.relay_umbrella_cv import (
    FEATURES,
    RelayBiasWindow,
    cross_bias_energies,
    raw_features,
)

LOGGER = logging.getLogger(__name__)


def digest(path: Path) -> str:
    """Return the SHA256 of a retained file."""
    return hashlib.sha256(path.read_bytes()).hexdigest()


def render_input(source: str) -> str:
    """Retain the native Hamiltonian and request zero-step energy and forces."""
    for key, value in {"nstlim": "0", "ntpr": "1", "ntwx": "1", "ntwr": "1"}.items():
        source, count = re.subn(rf"\b{key}\s*=\s*\d+", f"{key}={value}", source)
        if count != 1:
            raise ValueError(f"Expected exactly one {key}, got {count}")
    if "ntwf" in source:
        raise ValueError("Source already declares a force output frequency")
    return source.replace("ioutfm=1", "ntwf=1, ioutfm=1", 1)


def cartesian_gradient(xyz: np.ndarray, bias: RelayBiasWindow) -> np.ndarray:
    """Differentiate the declared no-half harmonic Amber restraint."""
    result = np.zeros_like(xyz)
    for name, center, force in zip(
        bias.feature_names, bias.centers_A, bias.force_constants, strict=True
    ):
        feature = FEATURES[name]
        value = feature.value(xyz)
        if abs(value - center) >= bias.outer_extent_A:
            raise ValueError("Probe requires central quadratic restraint region")
        ids = [atom - 1 for atom in feature.atom_ids]
        for left, right, sign in [(ids[0], ids[1], 1), (ids[2], ids[3], -1)]:
            delta = xyz[left] - xyz[right]
            term = 2 * force * (value - center) * sign * delta / np.linalg.norm(delta)
            result[left] += term
            result[right] -= term
    return result


def evaluate(
    folder: Path,
    source: str,
    seed: Rst7,
    xyz: np.ndarray,
    topology: Path,
    engine: Path,
    bias: RelayBiasWindow,
    biased: bool,
) -> dict:
    """Evaluate one exact-coordinate native energy and full force record."""
    folder.mkdir()
    restart = Rst7(natom=len(xyz))
    restart.coordinates = xyz.copy()
    restart.vels = np.asarray(seed.vels).copy()
    restart.box = np.asarray(seed.box).copy()
    restart.write(str(folder / "input.ncrst"), netcdf=True)
    (folder / "topology.prmtop").symlink_to(topology)
    (folder / "run.mdin").write_text(render_input(source))
    restraint = bias.restraint_text()
    if not biased:
        restraint = re.sub(r"\brk([23])=[^,\s]+", r"rk\1=0", restraint)
    (folder / "umbrella.RST").write_text(restraint)
    command = [
        str(engine),
        "-O",
        "-i",
        "run.mdin",
        "-p",
        "topology.prmtop",
        "-c",
        "input.ncrst",
        "-o",
        "run.mdout",
        "-r",
        "restart.ncrst",
        "-x",
        "coordinates.nc",
        "-frc",
        "forces.nc",
        "-inf",
        "mdinfo",
    ]
    if any(len(arg.encode()) >= 256 for arg in command[2:]):
        raise ValueError("Amber filename argument too long")
    with (folder / "engine.log").open("w") as log:
        process = subprocess.run(
            command, cwd=folder, stdout=log, stderr=log, check=False
        )
    (folder / "process.json").write_text(
        json.dumps(
            {
                "command": command,
                "exit_status": process.returncode,
                "integration_steps": 0,
                "inputs_sha256": {
                    name: digest(folder / name)
                    for name in ["input.ncrst", "run.mdin", "umbrella.RST"]
                },
            },
            indent=2,
        )
        + "\n"
    )
    if process.returncode:
        raise RuntimeError(f"Native zero-step evaluation failed: {folder}")
    return read_evaluation(folder, len(xyz))


def read_evaluation(folder: Path, atom_count: int) -> dict:
    """Read a retained successful zero-step result without rerunning the engine."""
    process = json.loads((folder / "process.json").read_text())
    if process["exit_status"] != 0 or process["integration_steps"] != 0:
        raise ValueError("Expected successful zero-step native evidence")
    for name, expected in process["inputs_sha256"].items():
        if digest(folder / name) != expected:
            raise ValueError("Native probe input hash mismatch")
    text = (folder / "run.mdout").read_text()
    energies = re.findall(r"RESTRAINT\s*=\s*([-+\d.Ee]+)", text)
    if not energies:
        raise ValueError("Native output lacks restraint energy")
    with netcdf_file(folder / "forces.nc", "r", mmap=False) as trajectory:
        forces = np.array(trajectory.variables["forces"].data, dtype=float)
    if forces.shape != (1, atom_count, 3) or not np.isfinite(forces).all():
        raise ValueError(f"Invalid native initial force array {forces.shape}")
    return {"energy": float(energies[0]), "forces": forces[0]}


def run(args: argparse.Namespace) -> None:
    """Record six native single points and fail unless energy/force parity passes."""
    if not args.analyze_existing:
        args.output.mkdir(parents=True, exist_ok=False)
    if (args.output / "acceptance.json").exists():
        raise FileExistsError("Refusing to overwrite an existing acceptance report")
    seed = Rst7.open(str(args.restart))
    xyz = np.asarray(seed.coordinates, dtype=float).reshape(-1, 3)
    bias = RelayBiasWindow(
        ("q_acyl", "q_del"), tuple(args.centers), tuple(args.force_constants)
    )
    source = args.mdin.read_text()
    expected = cartesian_gradient(xyz, bias)
    atom, axis = np.unravel_index(np.argmax(abs(expected)), expected.shape)
    step = 0.001
    rows = {}
    for label, shift in [("base", 0), ("plus", step), ("minus", -step)]:
        trial = xyz.copy()
        trial[atom, axis] += shift
        values = []
        for biased in [False, True]:
            folder = args.output / f"{label}_{'biased' if biased else 'zero'}"
            if args.analyze_existing:
                values.append(read_evaluation(folder, len(xyz)))
                continue
            values.append(
                evaluate(
                    folder,
                    source,
                    seed,
                    trial,
                    args.topology.resolve(),
                    args.engine.resolve(),
                    bias,
                    biased,
                )
            )
        energy = values[1]["energy"] - values[0]["energy"]
        raw = raw_features(trial, seed.box)
        predicted = cross_bias_energies(
            {name: [value] for name, value in raw.items()}, [bias]
        )[0, 0]
        rows[label] = {
            "native_bias_energy": energy,
            "predicted_bias_energy": float(predicted),
        }
        if label == "base":
            native_gradient = -(values[1]["forces"] - values[0]["forces"])
    force_error = float(np.max(abs(native_gradient - expected)))
    energy_error = max(
        abs(row["native_bias_energy"] - row["predicted_bias_energy"])
        for row in rows.values()
    )
    derivative = (
        rows["plus"]["native_bias_energy"] - rows["minus"]["native_bias_energy"]
    ) / (2 * step)
    derivative_error = float(abs(derivative - expected[atom, axis]))
    report = dict(
        rows=rows,
        native_force_max_error=force_error,
        native_energy_max_error=energy_error,
        finite_difference_error=derivative_error,
        finite_difference_step_A=step,
        atom_1based=int(atom + 1),
        axis=int(axis),
        tolerances=dict(
            energy_kcal_mol=0.00011,
            force_kcal_mol_A=0.003,
            native_energy_finite_difference=0.051,
        ),
        passed=bool(
            force_error < 0.003 and energy_error < 0.00011 and derivative_error < 0.051
        ),
        integration_steps=0,
        environment={
            key: os.environ.get(key)
            for key in ["OMP_NUM_THREADS", "AMBERHOME", "LD_LIBRARY_PATH"]
        },
        inputs_sha256={
            str(path): digest(path)
            for path in [
                args.restart,
                args.topology,
                args.mdin,
                args.engine,
                Path(__file__),
            ]
        },
    )
    (args.output / "acceptance.json").write_text(json.dumps(report, indent=2) + "\n")
    LOGGER.info("Native zero-step parity passed=%s", report["passed"])
    if not report["passed"]:
        raise RuntimeError("Native restraint energy/gradient parity failed")


def main() -> None:
    """Parse explicit pinned scientific inputs and run the qualification."""
    parser = argparse.ArgumentParser(description=__doc__)
    for name in ["restart", "topology", "mdin", "engine", "output"]:
        parser.add_argument(f"--{name}", type=Path, required=True)
    parser.add_argument("--centers", type=float, nargs=2, required=True)
    parser.add_argument("--analyze-existing", action="store_true")
    parser.add_argument("--force-constants", type=float, nargs=2, required=True)
    logging.basicConfig(level=logging.INFO)
    run(parser.parse_args())


if __name__ == "__main__":
    main()
