"""Verify native three-CV canaries without including them in PMF analysis."""

from __future__ import annotations

import json
import logging
from pathlib import Path
import re

import numpy as np
from parmed.amber import Rst7

from nyl12_covalent.amber_md_records import instantaneous_md_text
from nyl12_covalent.dftb_scc_validation import audit_dftb_scc
from nyl12_covalent.relay_umbrella_cv import RelayBiasWindow, raw_features
from nyl12_covalent.relay_umbrella_diagnostics import (
    _native_bias_records,
    _read_dumpave,
    _read_native_features,
    _step_origin_from_mdin,
)

LOGGER = logging.getLogger(__name__)


def main() -> None:
    """Check native trajectories, timing, all CVs, SCC and every printed bias."""
    base = Path(__file__).resolve().parent
    plans = json.loads((base / "canary_plan.json").read_text())
    rows = []
    for plan in plans:
        label = plan["label"]
        folder = base / "remote_canaries_attempt01/canary_outputs_attempt01" / label
        source = base / "canary_inputs" / label
        process = json.loads((folder / "process.json").read_text())
        if process["exit_status"] != 0 or process["integration_steps"] != 100:
            raise ValueError("Native canary process failed")
        mdin = (source / "run.mdin").read_text()
        restart = Rst7.open(str(source / "input.ncrst"))
        origin = _step_origin_from_mdin(mdin, restart.time)
        records, precision = _read_native_features(
            folder / "coordinates.nc", origin, 100, 10
        )
        dumpave = _read_dumpave(folder / "umbrella_coordinate.dat", cv_count=3)
        window = RelayBiasWindow(
            ("q_acyl", "q_act", "q_del"), tuple(plan["centers_A"]), (25.0, 50.0, 25.0)
        )
        bias, native, bounds, evaluated, epsilon = _native_bias_records(
            records, dumpave, window, precision
        )
        if native.shape != (10, 3) or evaluated.sum() != 9:
            raise ValueError("Wrong native3CV diagnostics dimensions")
        initial = raw_features(
            np.asarray(restart.coordinates).reshape(-1, 3), restart.box
        )
        record_map = {int(record["step"]): record for record in records}
        record_map[0] = initial
        if (
            max(
                abs(initial[name] - dumpave[0][index])
                for index, name in enumerate(window.feature_names)
            )
            > 0.0005
        ):
            raise ValueError("Native startup3CV mismatch")
        text = (folder / "run.mdout").read_text()
        scc = audit_dftb_scc(text)
        converged_steps = {
            int(value)
            for value in re.findall(r"SCC-DFTB for step\s+(\d+)\s+converged", text)
        }
        if converged_steps != set(range(1, 101)):
            raise ValueError(
                "SCC convergence not established for every integration step"
            )
        temperatures = [
            float(value)
            for value in re.findall(
                r"TEMP\(K\)\s*=\s*([-+\d.Ee]+)", instantaneous_md_text(text)
            )
        ]
        temperature_passed = len(temperatures) == 10 and all(
            np.isfinite(value) and 225 <= value <= 375 for value in temperatures
        )
        energy_rows = []
        for index, record in enumerate(records):
            if not evaluated[index]:
                continue
            values = np.array([record[name] for name in window.feature_names])
            delta = values - np.array(window.centers_A)
            expected = float(np.sum(np.array(window.force_constants) * delta**2))
            error = abs(expected - float(bias[index]))
            energy_rows.append(
                dict(
                    step=int(record["step"]),
                    native_dumpave_bias_kcal_mol=float(bias[index]),
                    analytic_coordinate_bias_kcal_mol=expected,
                    absolute_error_kcal_mol=error,
                    tolerance_kcal_mol=float(bounds[index]),
                    passed=bool(error <= bounds[index]),
                )
            )
        max_cv = max(
            abs(record[name] - dumpave[int(record["step"])][index])
            for record in records[:-1]
            for index, name in enumerate(window.feature_names)
        )
        rows.append(
            dict(
                label=label,
                passed=bool(
                    scc["passed"]
                    and temperature_passed
                    and all(row["passed"] for row in energy_rows)
                ),
                frames=10,
                native3CV_interior_frames=9,
                max_native_coordinate_cv_error_A=max_cv,
                native_coordinate_cv_tolerance_A=epsilon,
                serialization_tolerance_A=precision,
                energies=energy_rows,
                bias_source="three_independent_native_DUMPAVE_CVs",
                mdout_energy_pairing="Not paired: same NSTEP is not the qualified coordinate-energy clock; rejected interpretation retained separately",
                instantaneous_temperature_K=temperatures,
                every_integration_step_SCC_converged=True,
                scc=scc,
                process=process,
            )
        )
    result = dict(
        passed=all(row["passed"] for row in rows),
        canaries=rows,
        PMF_inclusion=False,
        sampling_converged=False,
        production_launched=False,
    )
    (base / "canary_acceptance.json").write_text(json.dumps(result, indent=2) + "\n")
    LOGGER.info("Native3CV canary acceptance passed=%s", result["passed"])
    if not result["passed"]:
        raise SystemExit(1)


if __name__ == "__main__":
    logging.basicConfig(level=logging.INFO)
    main()
