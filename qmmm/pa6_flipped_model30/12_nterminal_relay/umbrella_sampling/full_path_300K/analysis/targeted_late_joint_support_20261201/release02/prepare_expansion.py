"""Freeze twelve new matched late/bridge histories with exact native starts."""

from __future__ import annotations
from copy import deepcopy
import hashlib
import json
import math
from pathlib import Path
import shutil
import numpy as np
import parmed
from parmed.amber import Rst7
from parmed.amber.mask import AmberMask
from nyl12_covalent.relay_targeted import target_stage_input
from nyl12_covalent.relay_umbrella_cv import RelayBiasWindow, raw_features

BASE = Path(__file__).resolve().parent
REMOTE = Path("/data/jpc/projects/covalent-enzyme-design") / BASE.relative_to(
    "/data/jpc/covalent-enzyme-design"
)
ENGINE = "/data/jpc/code/ambertools26/venv/bin/sander"
ENV = dict(
    AMBERHOME="/data/jpc/code/ambertools26/venv",
    LD_LIBRARY_PATH="/data/jpc/code/ambertools26/venv/lib",
    CUDA_VISIBLE_DEVICES="",
    OMP_NUM_THREADS="1",
    OPENBLAS_NUM_THREADS="1",
    MKL_NUM_THREADS="1",
    NUMEXPR_NUM_THREADS="1",
)


def digest(path: Path) -> str:
    """Return SHA-256 of an existing file."""
    return hashlib.sha256(path.read_bytes()).hexdigest()


def write(path: Path, value: object) -> None:
    """Create an immutable initial JSON artifact."""
    with path.open("x") as stream:
        stream.write(json.dumps(value, indent=2) + "\n")


def remote(path: Path) -> str:
    """Translate only this release's paths to the selected execution host."""
    return str(REMOTE / path.relative_to(BASE))


def source_audit(parent: dict) -> dict:
    """Validate exact native atom inventory, proton owners and common boundary."""
    top = parmed.load_file(str(BASE / "inputs/system.prmtop"))
    if (
        len(top.atoms) != 104922
        or len(list(AmberMask(top, parent["system"]["active_mask"]).Selected())) != 4165
        or len(list(AmberMask(top, parent["system"]["qm_atom_ids_mask"]).Selected()))
        != 98
    ):
        raise ValueError("Physical/QM/active inventory changed")
    common = Rst7.open(str(BASE / "inputs/leave_N_seed01.ncrst"))
    exterior = np.ones(104922, dtype=bool)
    exterior[list(AmberMask(top, parent["system"]["active_mask"]).Selected())] = False
    records = {}
    for name, owner in [
        ("peak_Nalpha_primary", 13905),
        ("peak_Nalpha_validation", 13905),
        ("leave_N_seed01", 19929),
        ("leave_N_seed02", 19929),
        ("leave_N_seed03", 19929),
    ]:
        path = BASE / "inputs" / f"{name}.ncrst"
        r = Rst7.open(str(path))
        xyz = np.asarray(r.coordinates).reshape(-1, 3)
        if xyz.shape != (104922, 3) or not np.isfinite(xyz).all():
            raise ValueError("Invalid native coordinate inventory")
        drift = float(
            np.max(
                abs(
                    xyz[exterior]
                    - np.asarray(common.coordinates).reshape(-1, 3)[exterior]
                )
            )
        )
        if drift > 1e-4 or not np.allclose(r.box, common.box, atol=1e-5, rtol=0):
            raise ValueError("Common physical fixed exterior or box differs")
        owners = [13916, 13905, 19929]
        distances = {
            str(i): float(np.linalg.norm(xyz[13916] - xyz[i - 1])) for i in owners
        }
        if min(distances, key=distances.get) != str(owner):
            raise ValueError("Source HG1 state differs from prospective lineage")
        records[name] = dict(
            path=remote(path),
            sha256=digest(path),
            physical_atoms=104922,
            common_frozen_exterior_max_A=drift,
            HG1_owner_1based=owner,
            HG1_distances_A=distances,
            raw_features_A=raw_features(xyz, r.box),
            coordinate_modification="none",
        )
    return dict(
        topology_sha256=digest(BASE / "inputs/system.prmtop"),
        total_hydrogens=sum(a.atomic_number == 1 for a in top.atoms),
        records=records,
    )


def history(
    label: str,
    centers: list[float],
    source: dict,
    parent: dict,
    index: int,
    canary: bool = False,
) -> dict:
    """Build excluded gradual approach and thermalization then15ps production."""
    folder = BASE / ("canary_histories" if canary else "histories") / label
    folder.mkdir(parents=True)
    source_local = BASE / Path(source["path"]).relative_to(REMOTE)
    shutil.copy2(source_local, folder / "seed.ncrst")
    initial = np.array(
        [source["raw_features_A"][n] for n in ["q_acyl", "q_act", "q_del"]]
    )
    target = np.array(centers)
    ramp = max(1, int(math.ceil(float(np.max(abs(target - initial))) / 0.2)))
    bias = dict(
        feature_names=["q_acyl", "q_act", "q_del"],
        centers_A=centers,
        force_constants=[75.0, 100.0, 100.0],
        outer_extent_A=10.0,
    )
    schedules = []
    if canary:
        schedules.append(("canary_excluded", 100, False, (initial + np.clip(target - initial, -0.2, 0.2)).tolist()))
    else:
        schedules.extend(
            (
                "approach_ramp_excluded",
                2000,
                False,
                (initial + (target - initial) * fraction / ramp).tolist(),
            )
            for fraction in range(1, ramp + 1)
        )
        schedules.extend(
            ("equilibration_1ps_excluded", 2000, False, centers) for _ in range(5)
        )
        schedules.extend(("production", 10000, True, centers) for _ in range(3))
    stages = []
    mdin_source = (BASE / "inputs/source_dimer.mdin").read_text()
    for number, (role, steps, included, center) in enumerate(schedules, 1):
        stage = folder / f"{number:02d}_{role}"
        stage.mkdir()
        seed = 2031410000 + index * 100 + number
        text = target_stage_input(
            mdin_source,
            "production" if included else "equil",
            seed,
            parent["system"]["active_mask"],
            fresh=number == 1,
            steps=steps,
        )
        if canary:
            text = text.replace("ntwx=100", "ntwx=10")
        (stage / "run.mdin").write_text(text)
        stagebias = {**bias, "centers_A": center}
        (stage / "umbrella.RST").write_text(
            RelayBiasWindow(**stagebias).restraint_text()
        )
        stages.append(
            dict(
                label=stage.name,
                input=remote(stage / "run.mdin"),
                steps=steps,
                kind="production" if included else "equil",
                pmf_included=included,
                sampling_role=role,
                bias=stagebias,
                seed=seed,
            )
        )
    row = dict(
        label=label,
        seed=remote(folder / "seed.ncrst"),
        bias=bias,
        biased_cv_names=bias["feature_names"],
        stages=stages,
        source_lineage=source,
    )
    cfg = deepcopy(parent)
    cfg.update(
        windows=[row],
        topology=remote(BASE / "inputs/system.prmtop"),
        diagnostic_campaign_root=remote(folder),
        targets_plan=dict(sander=ENGINE, environment=ENV),
        frozen_files_sha256={},
        temperature_gate_K=[150.0, 450.0],
        production_horizon_ps=15.0,
        production_discard_once_ps=5.0,
    )
    write(
        folder / "analysis_request.json",
        dict(
            windows=[row],
            path_3cv_A=cfg["path_3cv_A"],
            temperature_K=300.0,
            physical_hamiltonian_sha256=cfg["physical_hamiltonian_sha256"],
        ),
    )
    write(folder / "prepared.json", cfg)
    (folder / "prepared.sha256").write_text(digest(folder / "prepared.json") + "\n")
    return dict(
        label=label,
        prepared=remote(folder / "prepared.json"),
        restart=remote(folder / "seed.ncrst"),
        lineage=dict(
            new_history=True,
            logical_state_id=f"targeted_late_support_20261201/{label}",
            new_independent_thermostat_seed=True,
            source_lineage=source,
            discard_once_ps=5,
            production_ps=15,
            HG1_allowed_owners=[13916, 13905, 19929],
            no_proton_state_censoring=True,
        ),
    )


def main() -> None:
    """Prepare bounded twelve-history expansion plus two excluded native canaries."""
    parent = json.loads((BASE / "inputs/parent_prepared.json").read_text())
    audit = source_audit(parent)
    write(BASE / "source_acceptance.json", audit)
    runtime = json.loads((BASE / "inputs/verbena_runtime.json").read_text())
    for path, expected in parent["targets_plan"]["runtime_sha256"].items():
        if path != ENGINE and runtime[path] != expected:
            raise ValueError(f"Physical parameter release differs {path}")
    targets = []
    for i, center in enumerate(
        [[0.75, 1.30, 0.40], [0.95, 1.20, 0.40], [1.10, 1.10, 0.40]], 1
    ):
        for role, leave in [("primary", "leave_N_seed01"), ("validation", "leave_N_seed02")]:
            for owner, source in [("Nalpha", f"peak_Nalpha_{role}"), ("leave", leave)]:
                targets.append((f"target_{i:02d}_{role}_{owner}", center, audit["records"][source]))
    jobs = [history(*target, parent, index) for index, target in enumerate(targets)]
    canaries = [
        history(
            "canary_Nalpha",
            [0.75, 1.30, 0.40],
            audit["records"]["peak_Nalpha_primary"],
            parent,
            80,
            True,
        ),
        history(
            "canary_leave",
            [0.75, 1.30, 0.40],
            audit["records"]["leave_N_seed01"],
            parent,
            81,
            True,
        ),
    ]
    common = dict(
        max_workers=12,
        wall_hours=48,
        runtime_sha256=runtime,
        parent_prefix_preserved=True,
        scientific_acceptance=False,
        sampling_converged=False,
        resource_budget=dict(
            cpu_workers=12,
            GPUs=0,
            physical_affinity="0-11",
            maximum_release_output_GiB=24,
            minimum_free_disk_GiB=15,
        ),
    )
    write(BASE / "manifest.json", dict(**common, jobs=jobs))
    write(BASE / "canary_manifest.json", dict(**common, jobs=canaries))
    frozen = {
        remote(p): digest(p)
        for p in BASE.rglob("*")
        if p.is_file()
        and "__pycache__" not in p.parts
        and p.name not in {"frozen_inputs.json", "frozen_inputs.sha256"}
    }
    write(BASE / "frozen_inputs.json", frozen)
    (BASE / "frozen_inputs.sha256").write_text(
        digest(BASE / "frozen_inputs.json") + "\n"
    )


if __name__ == "__main__":
    main()
