"""Verify existing point-followup artifacts without rerunning the analysis."""

from __future__ import annotations

import hashlib
import json
import logging
from pathlib import Path

import numpy as np

from source.geometry import KT

HERE = Path(__file__).resolve().parent


def main() -> None:
    """Check hashes, normalization, branch arithmetic and native bias bounds."""
    result = json.loads((HERE / "physical_qacyl_marginal.json").read_text())
    arrays = np.load(HERE / "physical_qacyl_marginal.npz")
    branches = json.loads((HERE / "owner_branch_partitions.json").read_text())
    frames = json.loads((HERE / "dominant_marginal_native_frames.json").read_text())["frames"]
    manifest = json.loads((HERE / "source_manifest.json").read_text())
    coverage = json.loads((HERE / "coverage_analysis.json").read_text())["totals"]
    partition = np.column_stack([
        [0 if f is None else np.exp(-f / KT) * result["ES_contact_mass"] for f in branches[name]]
        for name in ["OG1", "Nterm", "Nsub"]
    ]).sum(1)
    good = arrays["mass"] > 0
    checks = {
        "pinned_source_and_inputs_unchanged": all(hashlib.sha256(Path(f).read_bytes()).hexdigest() == digest for f, digest in manifest.items()),
        "two_jobs_exit0": all(json.loads((HERE / job / "status.json").read_text())["exit_status"] == 0 for job in ["job", "owner_branch_job"]),
        "all_frames_retained": int(arrays["counts"].sum()) == 135200 and result["overflow_frames"] == 0,
        "probability_normalized": bool(abs(arrays["mass"].sum() - 1) < 1e-12),
        "owner_partition_mass_parity": bool(np.allclose(partition, arrays["mass"], rtol=1e-12, atol=1e-100)),
        "common_reference_formula": bool(np.allclose(arrays["free_energy_kcal_mol"][good], -KT * np.log(arrays["mass"][good] / result["ES_contact_mass"]), rtol=0, atol=1e-12)),
        "native_three_donor_owner_parity": result["native_vs_three_donor_nearest_parity"],
        "native_bias_errors_within_recorded_bounds": all(abs(f["native_bias_kcal_mol"] - f["own_bias_total_computed_kcal_mol"]) <= f["native_bias_error_bound_kcal_mol"] for f in frames),
        "instrumented_analysis_coverage_ge80": coverage["percent_covered"] >= 80,
        "unsupported_cells_null": all(row["free_energy_kcal_mol"] is None for row in result["records"] if row["frames"] == 0),
    }
    acceptance = {"checks": checks, "coverage_actual_analysis": coverage, "status": "Direct physical point marginal, not a converged kinetic barrier or sufficient reaction coordinate", "new_MBAR_fits": 0, "new_uncertainty_intervals": 0, "MD_launched": False}
    (HERE / "acceptance.json").write_text(json.dumps(acceptance, indent=2) + "\n")
    if not all(checks.values()):
        raise ValueError("Followup acceptance failed: " + str(checks))
    files = [f for f in HERE.rglob("*") if f.is_file() and "__pycache__" not in str(f) and not f.name.startswith(".coverage") and f.name != "artifact_sha256.json"]
    (HERE / "artifact_sha256.json").write_text(json.dumps({str(f.relative_to(HERE)): hashlib.sha256(f.read_bytes()).hexdigest() for f in files}, indent=2) + "\n")
    logging.info("All%d followup checks passed", len(checks))


if __name__ == "__main__":
    logging.basicConfig(level=logging.INFO, format="%(levelname)s %(message)s")
    main()
