"""Compare existing Azalea CPU engine against exact Violet three-CV evaluations."""

import hashlib
import json
import logging
from pathlib import Path
import re

import numpy as np
from scipy.io import netcdf_file

LOGGER = logging.getLogger(__name__)
HERE = Path(__file__).resolve().parent
REFERENCE = HERE.parents[1] / "latest122_review_20261129_1424/joint_cv_preflight"


def digest(path: Path) -> str:
    """Return exact SHA256 identity."""
    return hashlib.sha256(path.read_bytes()).hexdigest()


def energies(path: Path) -> dict[str, float]:
    """Read explicitly printed native energy quantities without fitted substitutes."""
    text = path.read_text()
    result = {}
    for name in ("Etot", "EPtot", "RESTRAINT", "DFTBESCF"):
        matches = re.findall(r"\b" + name + r"\s*=\s*([-+\d.EeDd]+)", text)
        if not matches:
            raise ValueError(f"Missing native energy: {name} at {path}")
        result[name] = float(matches[-1].replace("D", "E"))
    if not np.isfinite(list(result.values())).all():
        raise ValueError("Nonfinite native energies")
    return result


def forces(path: Path) -> np.ndarray:
    """Read the full native force array, preserving all components."""
    with netcdf_file(str(path), "r", mmap=False) as stream:
        result = np.array(stream.variables["forces"][:], float)
    if not np.isfinite(result).all():
        raise ValueError("Nonfinite native Cartesian forces")
    return result


def main() -> None:
    """Require allfour process/energy/full-force cases and all16 SKF identities."""
    status = json.loads((HERE / "job/status.json").read_text())
    assert status["exit_status"] == 0 and status["ended_utc"]
    actual = json.loads((HERE / "runtime_actual_sha256.json").read_text())
    violet = json.loads(
        (HERE.parent / "runtime/runtime_expected_sha256.json").read_text()
    )
    engine = "/data/jpc/code/ambertools26/venv/bin/sander"
    parameters = {k: v for k, v in actual.items() if k != engine}
    assert len(parameters) == 16
    assert parameters == {k: v for k, v in violet.items() if k != engine}
    records = []
    for label in ("original_biased", "original_zero", "late_biased", "late_zero"):
        case = HERE / "native_outputs_attempt01" / label
        source = REFERENCE / "native_evaluations_attempt02" / label
        proof = json.loads((case / "process.json").read_text())
        assert proof["exit_status"] == 0 and proof["integration_steps"] == 0
        input_hashes = {}
        for name in ("input.ncrst", "run.mdin", "umbrella.RST"):
            input_hashes[name] = digest(case / name)
            assert input_hashes[name] == digest(source / name), name
        reference_energy, native_energy = (
            energies(source / "run.mdout"),
            energies(case / "run.mdout"),
        )
        error = {
            name: abs(native_energy[name] - value)
            for name, value in reference_energy.items()
        }
        assert max(error.values()) <= 0.00011
        reference_force, native_force = (
            forces(source / "forces.nc"),
            forces(case / "forces.nc"),
        )
        assert reference_force.shape == native_force.shape
        force_error = float(np.max(abs(reference_force - native_force)))
        assert force_error <= 0.003
        records.append(
            dict(
                label=label,
                passed=True,
                energy_error_kcal_mol=error,
                maximum_force_error_kcal_mol_A=force_error,
                all_forces_bitwise_equal=np.array_equal(reference_force, native_force),
                force_shape=list(native_force.shape),
                input_sha256=input_hashes,
                native_energies_kcal_mol=native_energy,
                mdout_sha256=digest(case / "run.mdout"),
                forces_sha256=digest(case / "forces.nc"),
            )
        )
    probe = json.loads((REFERENCE / "partial_results.json").read_text())
    restraint_parity = []
    for row in probe:
        native = next(r for r in records if r["label"] == row["label"] + "_biased")
        error = abs(
            native["native_energies_kcal_mol"]["RESTRAINT"]
            - row["expected_energy_kcal_mol"]
        )
        assert error < 0.00011
        restraint_parity.append(dict(label=row["label"], error_kcal_mol=error))
    result = dict(
        qualified=True,
        host="azalea",
        engine=engine,
        engine_sha256=actual[engine],
        engine_differs_from_violet=actual[engine] != violet[engine],
        parameter_files=16,
        all_parameter_hashes_match_violet=True,
        actual_runtime_sha256=actual,
        native_cases=records,
        native_three_cv_restraint_parity=restraint_parity,
        maximum_full_force_error_kcal_mol_A=max(
            r["maximum_force_error_kcal_mol_A"] for r in records
        ),
        process_complete=True,
        production_md_launched=False,
        qualification_scope="Fourexactnativezero-stepcases;physicalHamiltonian/fullforceand3CVrestraintparity",
        environment=json.loads((HERE / "environment.json").read_text()),
        process_sha256=digest(HERE / "job/status.json"),
    )
    (HERE / "acceptance.json").write_text(json.dumps(result, indent=2) + "\n")
    (HERE / "REPORT.md").write_text(
        "# Azalea native three-coordinate runtime qualification\n\n"
        "PASS: all four exact zero-step cases passed physical energy, DFTBESCF, "
        "restraint-energy and full Cartesian-force comparison with Violet. "
        "All 16 C/H/N/O SKF hashes match. Existing Azalea engine retained with "
        f"actual SHA256 `{actual[engine]}`.\n\n"
        f"Maximum full-force error: {result['maximum_full_force_error_kcal_mol_A']} kcal/mol/A. "
        "No MD production or concurrency benchmark was launched. Exact runtime "
        "environment, all hashes and per-case errors are in acceptance.json.\n"
    )
    LOGGER.info(
        "PASS all4nativecases;16SKF;maxfullforceerror=%s",
        result["maximum_full_force_error_kcal_mol_A"],
    )


if __name__ == "__main__":
    logging.basicConfig(level=logging.INFO)
    main()
