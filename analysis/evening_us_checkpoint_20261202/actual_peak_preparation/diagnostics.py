"""Preserve all native chemical branches and independently validate stage bias."""

from __future__ import annotations

import ast
from collections import Counter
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
from nyl12_covalent.relay_umbrella_projection import project_path

from nyl12_covalent import relay_umbrella_diagnostics as native_timing

# The frozen parent reader assumes0.5fs. This release explicitly uses0.25fs.
if native_timing.DT_PS != 0.0005:
    raise ValueError("Unexpected parent trajectory timing implementation")
native_timing.DT_PS = 0.00025

BASE = Path(__file__).resolve().parent


def diagnostics(cfg: dict, spec: dict, stage: Path) -> dict:
    """Check actual native CV/bias parity and export uncensored all-nine-H data."""
    receipt = extract_observables(
        Path(cfg["topology"]),
        stage / "trajectory.nc",
        cfg["roles_1based"],
        cfg["qm_ids"],
        stage / "observables",
    )
    if len(receipt["hydrogen_pool_1based"]) != 9:
        raise ValueError("Real N/O-bound QM H inventory differs from nine")
    mdin = (stage / "run.mdin").read_text()
    restart = Rst7.open(str(stage / "input.ncrst"))
    origin = _step_origin_from_mdin(mdin, float(restart.time))
    stride = int(re.search(r"\bntwx\s*=\s*(\d+)", mdin)[1])
    features, precision = _read_native_features(
        stage / "trajectory.nc", origin, spec["steps"], stride
    )
    values = {
        k: np.array([r[k] for r in features])
        for k in ["q_acyl", "q_act", "q_del", "q_h"]
    }
    biases = [RelayBiasWindow(**b) for b in [*cfg["all_biases"], spec["bias"]]]
    matrix = cross_bias_energies(values, biases)
    native, cvs, bound, evaluated, epsilon = _native_bias_records(
        features,
        _read_dumpave(stage / "umbrella_coordinate.dat", 3),
        biases[-1],
        precision,
    )
    _write_features_csv(
        stage / "raw_features.csv",
        stage / "observables/observables.csv",
        features,
        native,
        cvs,
        bound,
        evaluated,
        matrix[-1],
    )
    q = np.column_stack([values[k] for k in ["q_acyl", "q_act", "q_del"]])
    np.savez_compressed(
        stage / "samples_and_cross_bias.npz",
        q3=q,
        q_h=values["q_h"],
        bias_kcal_mol=matrix,
    )
    if matrix.shape != (67, len(q)) or not np.isfinite(matrix).all():
        raise ValueError("Actual67state stage cross-bias matrix invalid")
    result = {
        "frames": len(q),
        "all9_QM_proton_inventory_verified": True,
        "frames_censored": 0,
        "native_CV_tolerance_A": epsilon,
        "evaluated_frames": int(evaluated.sum()),
        "q3_mean": q.mean(0).tolist(),
        "q3_min": q.min(0).tolist(),
        "q3_max": q.max(0).tolist(),
        "cache_sha256": digest(stage / "samples_and_cross_bias.npz"),
        "sampling_converged": False,
        "accepted_for_pooling": False,
    }
    write_json(stage / "analysis_acceptance.json", result)
    return result


def support(cfg: dict, horizon: int) -> dict:
    """Report actual peak-bin occupancy, all proton states and descriptive halves."""
    result = {
        "production_ps": horizon,
        "discard_once_ps": 5,
        "sampling_converged": False,
        "accepted_for_pooling": False,
        "histories": {},
    }
    path = np.asarray(
        json.loads((BASE / "peak_reference.json").read_text())["path_3cv_A"]
    )
    for row in cfg["windows"]:
        rows = []
        qs = []
        for spec in row["stages"]:
            label = spec["label"]
            if (
                "_production_" not in label
                or label.endswith("_5ps")
                or int(label.split("_")[-1][:-2]) > horizon
            ):
                continue
            stage = BASE / row["label"] / label
            with np.load(stage / "samples_and_cross_bias.npz") as z:
                qs.append(z["q3"].copy())
            with (stage / "raw_features.csv").open() as stream:
                rows.extend(csv.DictReader(stream))
        if not qs:
            result["histories"][row["label"]] = {
                "retained_frames": 0,
                "peak_bin_frames": 0,
            }
            continue
        q = np.concatenate(qs)
        s = project_path(q, path)["s"]
        n = len(q) // 2
        states = {}
        for h in [1639, 2733, 2734, 13906, 13907, 13917, 13921, 13931, 19937]:
            labels = []
            for r in rows:
                d = ast.literal_eval(r["hydrogen_owner_distances_A"])[h]
                rank = sorted((float(v), str(k)) for k, v in d.items())
                a, b = rank[:2]
                labels.append(
                    "shared"
                    if b[0] - a[0] < 0.2 or (a[0] >= 1.1 and b[0] <= 1.3)
                    else a[1]
                )
            states[str(h)] = {
                "all": dict(Counter(labels)),
                "early": dict(Counter(labels[:n])),
                "late": dict(Counter(labels[n:])),
            }
        result["histories"][row["label"]] = {
            "retained_frames": len(q),
            "peak_bin_frames": int(np.sum((s >= 0.4) & (s < 0.425))),
            "q3_mean": q.mean(0).tolist(),
            "half_shift_A": (q[n:].mean(0) - q[:n].mean(0)).tolist(),
            "all9H_states": states,
        }
    write_json(BASE / f"support_{horizon:02d}ps.json", result)
    return result
