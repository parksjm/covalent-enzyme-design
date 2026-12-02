"""Prepare four new joint-tail histories through the qualified native adapter."""

from __future__ import annotations

import importlib.util
import json
from pathlib import Path

BASE = Path(__file__).resolve().parent
TARGET = [0.975, 1.30, 0.375]


def main() -> None:
    """Freeze exact chemistry, unique streams, ancestry, and finite job inputs."""
    spec = importlib.util.spec_from_file_location(
        "qualified_preparer", BASE / "prepare_expansion.py"
    )
    if spec is None or spec.loader is None:
        raise ImportError("Qualified preparation adapter unavailable")
    legacy = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(legacy)
    legacy.BASE = legacy.REMOTE = BASE
    parent = json.loads((BASE / "inputs/parent_prepared.json").read_text())
    audit = legacy.source_audit(parent)
    legacy.write(BASE / "source_acceptance.json", audit)
    runtime = json.loads((BASE / "inputs/verbena_runtime.json").read_text())
    for path, expected in parent["targets_plan"]["runtime_sha256"].items():
        if path != legacy.ENGINE and runtime[path] != expected:
            raise ValueError(f"Physical runtime changed: {path}")
    jobs = []
    for stream, role in enumerate(("primary", "validation")):
        for owner, source in (
            ("Nalpha", f"peak_Nalpha_{role}"),
            ("leave", f"leave_N_seed{stream + 1:02d}"),
        ):
            label = f"tail_{role}_{owner}"
            job = legacy.history(
                label, TARGET, audit["records"][source], parent, 1000 + len(jobs)
            )
            job["lineage"]["logical_state_id"] = f"joint_tail_support_20261202/{label}"
            jobs.append(job)
    canaries = [
        legacy.history(
            f"canary_{owner}", TARGET, audit["records"][source], parent, 1100 + i, True
        )
        for i, (owner, source) in enumerate(
            (("Nalpha", "peak_Nalpha_primary"), ("leave", "leave_N_seed01"))
        )
    ]
    seeds = []
    for job in jobs + canaries:
        cfg = json.loads(Path(job["prepared"]).read_text())
        stages = cfg["windows"][0]["stages"]
        seeds.extend(stage["seed"] for stage in stages)
        if job in jobs:
            production = [stage for stage in stages if stage["pmf_included"]]
            if (
                len(production) != 3
                or sum(stage["steps"] for stage in production) != 30000
            ):
                raise ValueError("Exactly15ps production required")
        for stage in stages:
            text = Path(stage["input"]).read_text()
            if f"ig={stage['seed']}" not in text or "qmcharge=-2" not in text.replace(
                " ", ""
            ):
                raise ValueError("Native seed or charge mismatch")
    if len(seeds) != len(set(seeds)) or not all(
        0 < seed < 2147483647 for seed in seeds
    ):
        raise ValueError("Stage streams must be unique positive int32 values")
    old = json.loads((BASE / "ancestry/old_manifest.json").read_text())
    old_centers = sorted(
        {
            tuple(
                json.loads(Path(j["prepared"]).read_text())["windows"][0]["bias"][
                    "centers_A"
                ]
            )
            for j in old["jobs"]
        }
    )
    if tuple(TARGET) in old_centers:
        raise ValueError("New center duplicates an existing target")
    common = dict(
        max_workers=4,
        wall_hours=48,
        runtime_sha256=runtime,
        parent_prefix_preserved=True,
        scientific_acceptance=False,
        sampling_converged=False,
        resource_budget=dict(
            cpu_workers=4,
            GPUs=0,
            physical_affinity="0-3",
            maximum_release_output_GiB=12,
            minimum_free_disk_GiB=15,
        ),
    )
    legacy.write(BASE / "manifest.json", dict(**common, jobs=jobs))
    legacy.write(BASE / "canary_manifest.json", dict(**common, jobs=canaries))
    legacy.write(
        BASE / "contract.json",
        dict(
            target=TARGET,
            old_centers=old_centers,
            coefficients=[75, 100, 100],
            outer_extent_A=10,
            histories=4,
            opposite_starts=2,
            independent_streams_per_start=2,
            excluded_preparation="Qualified <=0.2A per1ps ramps then5ps equilibration",
            production_ps=15,
            discard_production_once_ps=5,
            random_seeds=seeds,
            canary_scope="Paired50fs first-ramp native SCC/inventory/frozen/crossbias qualification; all later approach/equil stages independently gated before production",
            pooling="Forbidden until accepted10/15ps plus explicit full9H/joint-support review",
            stop_conditions=[
                "Native/SCC/parity/inventory/frozen-boundary failure",
                "48h deadline",
                "Free disk below15GiB",
            ],
            actual_science_acceptance=False,
        ),
    )
    frozen = {
        str(p): legacy.digest(p)
        for p in BASE.rglob("*")
        if p.is_file()
        and "__pycache__" not in p.parts
        and p.name not in {"frozen_inputs.json", "frozen_inputs.sha256"}
    }
    legacy.write(BASE / "frozen_inputs.json", frozen)
    (BASE / "frozen_inputs.sha256").write_text(
        legacy.digest(BASE / "frozen_inputs.json") + "\n"
    )


if __name__ == "__main__":
    main()
