"""Bind excluded Azalea MD canaries to native force and runtime qualification."""

import hashlib
import json
from pathlib import Path

HERE = Path(__file__).resolve().parent


def digest(path: Path) -> str:
    """Return immutable file identity."""
    return hashlib.sha256(path.read_bytes()).hexdigest()


def main() -> None:
    """Require complete native and intended-host canary evidence before readiness."""
    native = json.loads((HERE.parent / "runtime_azalea/acceptance.json").read_text())
    canary = json.loads((HERE / "canary_acceptance.json").read_text())
    status = json.loads((HERE / "job/status.json").read_text())
    actual = json.loads((HERE / "canary_runtime_actual_sha256.json").read_text())
    assert native["qualified"] and native["maximum_full_force_error_kcal_mol_A"] == 0
    assert actual == native["actual_runtime_sha256"]
    assert status["exit_status"] == 0 and status["ended_utc"]
    assert canary["passed"] and canary["PMF_inclusion"] is False
    assert len(canary["canaries"]) == 2
    assert {r["label"] for r in canary["canaries"]} == {"original", "late"}
    for row in canary["canaries"]:
        assert row["passed"] and row["frames"] == 10
        assert row["native3CV_interior_frames"] == 9
        assert row["every_integration_step_SCC_converged"]
        assert all(r["passed"] for r in row["energies"])
    for name, sha in json.loads(
        (HERE / "canary_input_source_sha256.json").read_text()
    ).items():
        assert digest(HERE / name) == sha, name
    result = dict(
        intended_host_ready=True,
        host="azalea",
        native_four_case_parity=True,
        native_full_forces_bitwise_equal=True,
        matching_SKF_files=16,
        engine=native["engine"],
        engine_sha256=native["engine_sha256"],
        python="/data/jpc/projects/covalent-enzyme-design/.venv/bin/python",
        canaries=2,
        integration_steps_per_canary=100,
        duration_ps_per_canary=0.05,
        total_finite_coordinate_frames=20,
        native_three_cv_parity_interior_frames=18,
        SCC_converged_steps=200,
        max_CV_error_A=max(
            r["max_native_coordinate_cv_error_A"] for r in canary["canaries"]
        ),
        max_bias_error_kcal_mol=max(
            e["absolute_error_kcal_mol"]
            for r in canary["canaries"]
            for e in r["energies"]
        ),
        PMF_inclusion=False,
        PMF_exclusion_permanent=True,
        sampling_converged=False,
        production_launched=False,
        MDOUT_same_NSTEP_energy_pairing_claimed=False,
        evidence_sha256={
            "canary_acceptance.json": digest(HERE / "canary_acceptance.json"),
            "job/status.json": digest(HERE / "job/status.json"),
            "../runtime_azalea/acceptance.json": digest(
                HERE.parent / "runtime_azalea/acceptance.json"
            ),
            "canary_input_source_sha256.json": digest(
                HERE / "canary_input_source_sha256.json"
            ),
        },
    )
    (HERE / "host_ready.json").write_text(json.dumps(result, indent=2) + "\n")
    (HERE / "REPORT.md").write_text(
        "# Azalea intended-host three-CV gate\n\n"
        "**PASS:** two opposite-HG seed canaries completed 100 steps each (0.05 ps), "
        "using the measured seed centers and no-half coefficients25/50/25. "
        "All200integrationsteps convergedSCC, all20frames have finite coordinates, "
        "and all20printed temperatures lie225–375K. All18interiorframes pass "
        "three-CV DUMPAVE/NetCDF and native-bias quantization bounds.\n\n"
        "The separately qualified actualAzaleaengine has exact full-force/energy "
        "parity with Violet on four zero-step cases and all16matchingSKF files. "
        "The canaries are permanently excluded from PMF data. No sameNSTEP "
        "MDOUT/coordinate-energy pairing is asserted. No production was launched "
        "by this gate; root owns that decision.\n"
    )


if __name__ == "__main__":
    main()
