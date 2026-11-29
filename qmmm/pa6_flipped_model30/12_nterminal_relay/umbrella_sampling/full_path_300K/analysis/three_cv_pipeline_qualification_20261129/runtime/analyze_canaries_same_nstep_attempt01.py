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
        energies = {}
        for block in re.split(r"(?=\bNSTEP\s*=)", instantaneous_md_text(text)):
            step_match = re.match(r"NSTEP\s*=\s*(\d+)", block)
            energy_match = re.search(r"\bRESTRAINT\s*=\s*([-+\d.Ee]+)", block)
            if step_match and energy_match:
                step = int(step_match.group(1))
                if step in energies:
                    raise ValueError("Duplicate instantaneous energy step")
                energies[step] = float(energy_match.group(1))
        if set(energies) != set(range(10, 101, 10)):
            raise ValueError(f"Missing printed energy steps: {set(energies)}")
        energy_rows = []
        for step, printed in energies.items():
            record = record_map[step]
            delta = np.array(
                [record[name] for name in window.feature_names]
            ) - np.array(window.centers_A)
            if np.max(abs(delta)) >= 10:
                raise ValueError("Canary outside quadratic region")
            expected = float(np.sum(np.array(window.force_constants) * delta**2))
            tolerance = (
                float(
                    np.sum(
                        2
                        * np.array(window.force_constants)
                        * (abs(delta) + precision)
                        * precision
                    )
                )
                + 0.00011
            )
            error = abs(expected - printed)
            energy_rows.append(
                dict(
                    step=step,
                    printed_kcal_mol=printed,
                    analytic_kcal_mol=expected,
                    absolute_error_kcal_mol=error,
                    tolerance_kcal_mol=tolerance,
                    passed=error <= tolerance,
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
                    scc["passed"] and all(row["passed"] for row in energy_rows)
                ),
                frames=10,
                native3CV_interior_frames=9,
                max_native_coordinate_cv_error_A=max_cv,
                native_coordinate_cv_tolerance_A=epsilon,
                serialization_tolerance_A=precision,
                energies=energy_rows,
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
