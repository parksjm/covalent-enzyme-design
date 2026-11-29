"""Compare retained DGX and frozen Violet full Hamiltonian evaluations."""

from __future__ import annotations

import json
import logging
from pathlib import Path
import re

import numpy as np
from scipy.io import netcdf_file

LOGGER = logging.getLogger(__name__)


def main() -> None:
    """Require the original energy and full Cartesian force tolerances."""
    base = Path(__file__).resolve().parent
    analysis = base.parents[2]
    reference = (
        analysis
        / "latest122_review_20261129_1424/joint_cv_preflight/native_evaluations_attempt02"
    )
    candidate = base / "remote_canaries_attempt01/native_outputs_attempt01"
    rows = []
    values = {}
    for label in ("original_biased", "original_zero", "late_biased", "late_zero"):
        pair = []
        for folder in (reference / label, candidate / label):
            text = (folder / "run.mdout").read_text()
            energies = {
                key: float(
                    re.search(r"\b" + key + r"\s*=\s*([-+\d.Ee]+)", text).group(1)
                )
                for key in ("Etot", "EPtot", "RESTRAINT", "DFTBESCF")
            }
            with netcdf_file(folder / "forces.nc", "r", mmap=False) as stream:
                forces = np.array(stream.variables["forces"].data, dtype=float)
            if forces.shape != (1, 104922, 3) or not np.isfinite(forces).all():
                raise ValueError("Incomplete or nonfinite physical force array")
            pair.append((energies, forces))
        delta = {key: pair[1][0][key] - pair[0][0][key] for key in pair[0][0]}
        force_error = float(np.max(abs(pair[1][1] - pair[0][1])))
        rows.append(
            dict(
                label=label,
                energy_delta_kcal_mol=delta,
                full_force_max_abs_delta_kcal_mol_A=force_error,
                passed=bool(
                    all(abs(x) <= 0.00011 for x in delta.values())
                    and force_error <= 0.003
                ),
            )
        )
        values[label] = pair
    bias_rows = []
    for label in ("original", "late"):
        reference_bias = values[label + "_biased"][0][1] - values[label + "_zero"][0][1]
        candidate_bias = values[label + "_biased"][1][1] - values[label + "_zero"][1][1]
        error = float(np.max(abs(candidate_bias - reference_bias)))
        bias_rows.append(
            dict(
                label=label,
                isolated_bias_force_max_abs_delta_kcal_mol_A=error,
                passed=error <= 0.003,
            )
        )
    result = dict(
        passed=all(x["passed"] for x in rows + bias_rows),
        full_hamiltonian=rows,
        isolated_bias=bias_rows,
        energy_tolerance_kcal_mol=0.00011,
        full_force_tolerance_kcal_mol_A=0.003,
        production_launched=False,
        sampling_converged=False,
    )
    (base / "crosshost_acceptance.json").write_text(json.dumps(result, indent=2) + "\n")
    LOGGER.info(
        "DGX full-Hamiltonian parity=%s maxforceerror=%g",
        result["passed"],
        max(row["full_force_max_abs_delta_kcal_mol_A"] for row in rows),
    )
    if not result["passed"]:
        raise SystemExit(1)


if __name__ == "__main__":
    logging.basicConfig(level=logging.INFO)
    main()
