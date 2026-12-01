"""Run bounded DIRECT canaries then six paired proton-owner diagnostics."""

from concurrent.futures import ThreadPoolExecutor
from datetime import datetime, timezone
import json
import logging
from pathlib import Path
import time
from typing import Any

import numpy as np
import parmed
from parmed.amber import Rst7
from parmed.amber.mask import AmberMask
from scipy.io import netcdf_file
from nyl12_covalent.neb_umbrella_campaign import digest, write_json
from nyl12_covalent.neb_umbrella_runtime import _run_stage
from nyl12_covalent.neb_umbrella_segments import _checkpoint
from nyl12_covalent.neb_umbrella_observables import extract_observables
from nyl12_covalent.neb_umbrella_bias import HarmonicWindow, bias_energy
from nyl12_covalent.relay_umbrella_runtime import native_acceptance

BASE = Path(__file__).parent.resolve()
LOGGER = logging.getLogger(__name__)
CFG = json.loads((BASE / "prepared.json").read_text())
ENV = dict(
    AMBERHOME="/data/jpc/code/ambertools26/venv",
    LD_LIBRARY_PATH="/data/jpc/code/ambertools26/venv/lib",
    OMP_NUM_THREADS="1",
    OPENBLAS_NUM_THREADS="1",
    MKL_NUM_THREADS="1",
)
START = time.monotonic()


def verify() -> None:
    """Fail explicitly if any pinned input/source changed."""
    if digest(Path(CFG["sander"])) != CFG["runtime_sander_sha256"]:
        raise ValueError("Execution-host qualifiedSander changed")
    for name, expected in json.loads((BASE / "manifest.json").read_text()).items():
        if digest(BASE / name) != expected:
            raise ValueError(f"Input/source changed: {name}")
    if time.monotonic() - START > 48 * 3600:
        raise TimeoutError("Finite48hour budget exhausted")


def diagnostics(row: dict[str, Any], stage: Path) -> dict[str, Any]:
    """Export actual all-frame q coordinates and full69-state cross-bias cache."""
    extract_observables(
        Path(CFG["topology"]),
        stage / "trajectory.nc",
        CFG["roles_1based"],
        CFG["qm_ids"],
        stage / "observables",
    )
    with netcdf_file(str(stage / "trajectory.nc"), "r", mmap=True) as nc:
        ids = [
            CFG["roles_1based"][k] - 1
            for k in ["carbon", "leaving_n", "og1", "hg1", "nalpha"]
        ]
        xyz = np.array(nc.variables["coordinates"][:, ids, :], dtype=float)
    c, n, o, h, a = [xyz[:, i] for i in range(5)]
    cn, co, oh, nh, ah = [
        np.linalg.norm(v - w, axis=1)
        for v, w in [(c, n), (c, o), (o, h), (n, h), (a, h)]
    ]
    q = np.column_stack([cn - co, oh - nh])
    q3 = np.column_stack([cn - co, oh - ah, ah - nh])
    old = json.loads((BASE / "parent_prepared.json").read_text())
    biases = [r["bias"] for r in old["windows"]] + [r["bias"] for r in CFG["windows"]]
    matrix = np.array(
        [
            [bias_energy(tuple(sample), HarmonicWindow(**b)) for sample in q]
            for b in biases
        ]
    )
    # Exact duplicate centers must have identical native-restraint definitions and matrix rows.
    for index, target in enumerate(CFG["windows"]):
        assert target["bias"] == old["windows"][target["target"] - 1]["bias"]
        assert np.array_equal(matrix[63 + index], matrix[target["target"] - 1])
    distances = np.column_stack([oh, nh, ah])
    order = np.sort(distances, axis=1)
    ambiguous = (order[:, 1] - order[:, 0] < 0.2) | (
        (order[:, 0] >= 1.1) & (order[:, 1] <= 1.3)
    )
    labels = np.array(["OG", "Nleave", "Nalpha"])[distances.argmin(axis=1)]
    summary = dict(
        frames=len(q),
        raw_nearest_owner_counts={
            k: int(np.sum(labels == k)) for k in ["OG", "Nleave", "Nalpha"]
        },
        shared_or_ambiguous_frames=int(ambiguous.sum()),
        q3_median_A=np.median(q3, axis=0).tolist(),
        distance_medians_A=dict(
            zip(
                ["C_Nleave", "C_OG", "OG_H", "Nleave_H", "Nalpha_H"],
                [float(np.median(v)) for v in [cn, co, oh, nh, ah]],
            )
        ),
        retained_all_frames=True,
        bias_matrix_shape=list(matrix.shape),
        source_prepared="prepared.json",
        source_prepared_sha256=digest(BASE / "prepared.json"),
        actual_bias_definitions=biases,
        sampling_converged=False,
    )
    np.savez_compressed(
        stage / "samples_and_cross_bias.npz",
        cv_values=q,
        q3=q3,
        distances_A=np.column_stack([cn, co, oh, nh, ah]),
        bias_kcal_mol=matrix,
        ambiguous=ambiguous,
    )
    with np.load(stage / "samples_and_cross_bias.npz") as cache:
        assert cache["bias_kcal_mol"].shape == (69, len(q))
        assert np.array_equal(cache["cv_values"], q)
    write_json(stage / "analysis_request.json", summary)
    return summary


def stage_run(
    row: dict[str, Any], label: str, steps: int, start: Path
) -> dict[str, Any]:
    """Execute one stage and apply independent process/scientific gates."""
    verify()
    stage = BASE / row["label"] / label
    if (stage / "process.json").exists():
        raise FileExistsError(stage)
    write_json(
        BASE / row["label"] / "state.json",
        dict(process_state="running", stage=label, scientific_acceptance=False),
    )
    original = Rst7.open(str(BASE / row["label"] / "seed.rst7"))
    baseline = np.asarray(original.coordinates).reshape(-1, 3)
    topology = parmed.load_file(CFG["topology"])
    movable = np.zeros(len(baseline), dtype=bool)
    movable[list(AmberMask(topology, CFG["active_mask"]).Selected())] = True
    write_json(
        stage / "input_identity.json",
        dict(
            sha256={
                str(p): digest(p)
                for p in [
                    BASE / "prepared.json",
                    BASE / "manifest.json",
                    Path(CFG["topology"]),
                    start,
                    stage / "run.mdin",
                    stage / "umbrella.RST",
                ]
            },
            environment=ENV,
        ),
    )
    restart = _run_stage(stage, Path(CFG["sander"]), Path(CFG["topology"]), start, ENV)
    acceptance = native_acceptance(stage, steps, CFG["temperature_gate_K"])
    checkpoint, _ = _checkpoint(restart, baseline, movable, original.box)
    acceptance.update(checkpoint)
    write_json(stage / "acceptance.json", acceptance)
    result = diagnostics(row, stage)
    write_json(
        BASE / row["label"] / "state.json",
        dict(
            process_state="stage_accepted",
            stage=label,
            scientific_acceptance=False,
            diagnostics=result,
        ),
    )
    return result


def canary(row: dict[str, Any]) -> dict[str, Any]:
    """Run excluded100step native validation on each exact owner start."""
    return stage_run(row, "00_canary", 100, BASE / row["label"] / "seed.rst7")


def production(row: dict[str, Any]) -> dict[str, Any]:
    """Run5ps excluded equilibration then15ps production, burn first5ps once."""
    prior = "00_canary"
    result = {}
    for label in [
        "01_equilibration",
        "02_production_5ps",
        "03_production_10ps",
        "04_production_15ps",
    ]:
        result = stage_run(
            row, label, 10000, BASE / row["label"] / prior / "restart.ncrst"
        )
        prior = label
        if "production" in label:
            checkpoint(label)
    write_json(
        BASE / row["label"] / "state.json",
        dict(
            process_state="completed_15ps",
            production_ps=15,
            production_discard_once_ps=5,
            retained_ps=10,
            scientific_acceptance=False,
            sampling_converged=False,
        ),
    )
    return result


def checkpoint(label: str) -> None:
    """Write deterministic paired diagnostic milestones without convergence claims."""
    histories = {}
    for row in CFG["windows"]:
        path = BASE / row["label"] / label / "analysis_request.json"
        if path.is_file():
            histories[row["label"]] = json.loads(path.read_text())
    write_json(
        BASE / f"paired_{label}.json",
        dict(
            observed_utc=datetime.now(timezone.utc).isoformat(),
            completed=len(histories),
            required=6,
            histories=histories,
            production_discard_once_ps=5,
            scientific_acceptance=False,
            sampling_converged=False,
        ),
    )


def main() -> None:
    """Require all actual native/export/cache gates before six production workers."""
    logging.basicConfig(level=logging.INFO)
    verify()
    write_json(
        BASE / "state.json",
        dict(
            process_state="native_canaries_running",
            workers=6,
            scientific_acceptance=False,
        ),
    )
    with ThreadPoolExecutor(max_workers=6) as executor:
        outcomes = list(executor.map(canary, CFG["windows"]))
        assert all(
            r["frames"] == 10 and r["bias_matrix_shape"] == [69, 10] for r in outcomes
        )
        matrices = []
        for row in CFG["windows"]:
            with np.load(
                BASE / row["label"] / "00_canary/samples_and_cross_bias.npz"
            ) as data:
                matrices.append(data["bias_kcal_mol"].copy())
        combined = np.concatenate(matrices, axis=1)
        assert combined.shape == (69, 60)
        np.savez_compressed(
            BASE / "actual_all6_canary_integration.npz", bias_kcal_mol=combined
        )
        write_json(
            BASE / "native_export_cache_gate.json",
            dict(
                accepted=True,
                actual_native_histories=6,
                actual_frames=60,
                complete_matrix_shape=[69, 60],
                exact_duplicate_bias_rows_verified=True,
                source_prepared_sha256=digest(BASE / "prepared.json"),
                physical_settings_unchanged=True,
                accepted_for_pooling=False,
                scientific_acceptance=False,
            ),
        )
        write_json(
            BASE / "state.json",
            dict(
                process_state="production_active",
                workers=6,
                finite_budget_hours=48,
                scientific_acceptance=False,
            ),
        )
        list(executor.map(production, CFG["windows"]))
    write_json(
        BASE / "state.json",
        dict(
            process_state="completed_15ps_all6",
            scientific_acceptance=False,
            sampling_converged=False,
        ),
    )


if __name__ == "__main__":
    try:
        main()
    except Exception as error:
        write_json(
            BASE / "state.json",
            dict(
                process_state="failed",
                error=f"{type(error).__name__}: {error}",
                scientific_acceptance=False,
            ),
        )
        LOGGER.exception("DIRECT targeted release failed; original jobs untouched")
        raise
