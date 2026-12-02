"""Native3CV/all-proton exporter for the isolated DIRECT midpoint pilot."""

import csv
import json
from pathlib import Path
import re

import numpy as np
from parmed.amber import Rst7
from nyl12_covalent.neb_umbrella_campaign import digest, write_json
from nyl12_covalent.neb_umbrella_observables import extract_observables
from nyl12_covalent.relay_umbrella_cv import RelayBiasWindow, cross_bias_energies
from nyl12_covalent.relay_umbrella_diagnostics import (
    _native_bias_records,
    _read_dumpave,
    _read_native_features,
    _step_origin_from_mdin,
    _write_features_csv,
)

BASE = Path(__file__).resolve().parent
CFG = json.loads((BASE / "prepared.json").read_text())


def diagnostics(row: dict, stage: Path, steps: int) -> dict:
    """Export all real-QM proton observations and native-aligned67-bias matrix."""
    receipt = extract_observables(
        Path(CFG["topology"]),
        stage / "trajectory.nc",
        CFG["roles_1based"],
        CFG["qm_ids"],
        stage / "observables",
    )
    if len(receipt["hydrogen_pool_1based"]) != 9:
        raise ValueError("Qualified real N/O-bound QM proton inventory changed")
    mdin = (stage / "run.mdin").read_text()
    restart = Rst7.open(str(stage / "input.ncrst"))
    origin = _step_origin_from_mdin(mdin, float(restart.time))
    stride = int(re.search(r"\bntwx\s*=\s*(\d+)", mdin)[1])
    features, precision = _read_native_features(
        stage / "trajectory.nc", origin, steps, stride
    )
    values = {
        k: np.array([r[k] for r in features])
        for k in ("q_acyl", "q_act", "q_del", "q_h")
    }
    biases = [RelayBiasWindow(**b) for b in CFG["all_biases"]]
    matrix = cross_bias_energies(values, biases)
    index = CFG["old63_count"] + next(
        i for i, r in enumerate(CFG["windows"]) if r["label"] == row["label"]
    )
    native, cvs, bound, evaluated, epsilon = _native_bias_records(
        features,
        _read_dumpave(stage / "umbrella_coordinate.dat", 3),
        biases[index],
        precision,
    )
    target = row["bias"]["centers_A"][2]
    if not np.allclose(
        matrix[index] - matrix[25],
        10 * (values["q_act"] - target) ** 2,
        rtol=0,
        atol=1e-10,
    ):
        raise ValueError(
            "Old twoCV coefficients/centers changed or third bias convention differs"
        )
    _write_features_csv(
        stage / "raw_features.csv",
        stage / "observables/observables.csv",
        features,
        native,
        cvs,
        bound,
        evaluated,
        matrix[index],
    )
    q3 = np.column_stack([values[k] for k in ("q_acyl", "q_act", "q_del")])
    np.savez_compressed(
        stage / "samples_and_cross_bias.npz",
        feature_values=q3,
        q_h_A=values["q_h"],
        bias_kcal_mol=matrix,
        labels=np.array(
            [f"original{i + 1:03d}" for i in range(63)]
            + [r["label"] for r in CFG["windows"]]
        ),
    )
    with np.load(stage / "samples_and_cross_bias.npz") as cache:
        if (
            cache["bias_kcal_mol"].shape != (67, steps // stride)
            or not np.isfinite(cache["bias_kcal_mol"]).all()
        ):
            raise ValueError("Actual all67 bias cache shape/finiteness gate failed")
    with (stage / "observables/observables.csv").open() as stream:
        owners = list(csv.DictReader(stream))
    summary = {
        "frames": len(q3),
        "q3_mean_A": q3.mean(0).tolist(),
        "q3_min_A": q3.min(0).tolist(),
        "q3_max_A": q3.max(0).tolist(),
        "all9_QM_proton_inventory_verified": True,
        "frames_censored": 0,
        "native_bias_evaluated_frames": int(evaluated.sum()),
        "native_CV_tolerance_A": epsilon,
        "cross_bias_shape": list(matrix.shape),
        "proton_owner_flags": receipt["owner_changed_frames"],
        "all_finite_chemical_branches_retained": True,
        "Nalpha_pool_coordination_mean": float(
            np.mean([float(r["cn_nalpha_hpool"]) for r in owners])
        ),
        "cache_sha256": digest(stage / "samples_and_cross_bias.npz"),
        "observables_receipt_sha256": digest(stage / "observables/observables.json"),
        "raw_features_sha256": digest(stage / "raw_features.csv"),
        "accepted_for_pooling": False,
        "sampling_converged": False,
    }
    write_json(stage / "analysis_acceptance.json", summary)
    return summary
