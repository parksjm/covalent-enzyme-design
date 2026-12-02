"""Freeze generic downstream processing for the bounded independently generated arm."""

from __future__ import annotations
import copy
import argparse
from datetime import datetime
import hashlib
import json
from pathlib import Path
import shutil
import sys
import time
from typing import Any

ROOT = Path("/data/jpc/covalent-enzyme-design")
PARSER = argparse.ArgumentParser()
PARSER.add_argument("--output", type=Path, required=True)
PARSER.add_argument("--cohort", type=Path, required=True)
ARGS = PARSER.parse_args()
HERE = ARGS.output.resolve()
HERE.mkdir(parents=True, exist_ok=False)
CAMPAIGN = Path(
    "/data/jpc/covalent-enzyme-design/design/nyl12_balanced_continuation96_20261202"
)
PILOT = ROOT / "design/nyl12_tail_pilot_20261129"
OLD = PILOT / "downstream/release02"
SOURCE = OLD / "source"
sys.path.insert(0, str(Path(__file__).resolve().parent / "runtime/src"))
from nyl12_covalent.design_pipeline_builder import build_plan  # noqa: E402


def read(path: Path) -> dict[str, Any]:
    """Read a required explicit input."""
    return json.loads(path.read_text())


def digest(path: Path) -> str:
    """Hash retained source/input artifacts."""
    return hashlib.sha256(path.read_bytes()).hexdigest()


def write(path: Path, value: Any) -> None:
    """Create a new immutable release artifact."""
    path.parent.mkdir(parents=True, exist_ok=True)
    with path.open("x") as out:
        json.dump(value, out, indent=2, allow_nan=False)
        out.write("\n")


def main() -> None:
    """Bind18 finite cases to frozen chemistry, source receipts and resource slots."""
    cohort_path = ARGS.cohort.resolve()
    cohort = read(cohort_path)
    oldplan = read(OLD / "plan.json")
    spec = read(OLD / "builder_spec.json")
    deadline = datetime.fromisoformat(cohort["overall_cutoff"]).timestamp()
    cases = cohort["cases"]
    names = [row["identity"] for row in cases]
    selection = HERE / "selection.json"
    write(selection, {"approved": True, "case_ids": names})
    basepins = {
        str(path): digest(path)
        for path in [cohort_path, selection, Path(cohort["accepted_generation"])]
    }
    generation = read(Path(cohort["accepted_generation"]))
    assert generation["accepted"] is True
    metadata, configs, basecases, parents = [], {}, [], {"WT": None}
    runtimes = read(PILOT / "gpu_runtime_by_uuid_release01.json")
    gpus = list(runtimes)
    for index, upstream in enumerate(cases):
        cid, candidate, seed = (
            upstream["identity"],
            upstream["candidate"],
            upstream["seed"],
        )
        if candidate == "WT":
            oldcase = next(row for row in oldplan["cases"] if row["case_id"] == cid)
            configpath = OLD / "configs" / f"{cid}.json"
            config = read(configpath)
            meta = next(
                row
                for row in read(OLD / "cohort_metadata.json")["cases"]
                if row["case_id"] == cid
            )
        else:
            record = read(CAMPAIGN / "upstream/candidate_records" / f"{candidate}.json")
            meta = {**record, "case_id": cid, "candidate": candidate, "seed": seed}
            parents[candidate] = record["source_parent"]
            oldcase = copy.deepcopy(oldplan["cases"][0])
            oldcase.update(case_id=cid, candidate=candidate, seed=seed)
            config = read(OLD / "configs/tail_39_seed_2026113003.json")
            adapter = HERE / "native_adapters" / cid
            config["case"] = {
                "case": cid,
                "candidate": candidate,
                "seed": seed,
                "case_input": str(adapter / "case_input.json"),
                "native_receipt": str(adapter / "native.json"),
            }
            write(
                adapter / "case_input.json",
                {
                    **config["case"],
                    "sequences": {
                        "alpha": record["alpha_sequence"],
                        "beta": record["beta_sequence"],
                    },
                },
            )
            config["native_adapter"]["native_receipt"] = upstream["native_prediction"]
            config["native_adapter"]["input"] = str(
                CAMPAIGN / "upstream/inputs" / f"{cid}.yaml"
            )
            config["native_qc"] = upstream["assessment"]
            config["native_scoring_receipt"] = upstream["native_prediction"]
            config["work"] = str(HERE / "amber" / cid)
            gpu = gpus[index % 2]
            config["gpu_runtime"] = runtimes[gpu]
            config["minimizer_options"]["remote_amber"].update(
                gpu_uuid=gpu,
                base=str(PILOT / "remote_amber/continuation96_20261202" / cid),
                session=f"continued_{cid}",
                finish_deadline_unix=deadline - 300,
            )
            configpath = HERE / "configs" / f"{cid}.json"
            write(configpath, config)
        stages = oldcase["stages"]
        for stage in [
            "generation",
            "selection",
            "boltz_input",
            "prediction",
            "native_qc",
        ]:
            stages[stage]["input_sha256"] = basepins
            stages[stage].pop("receipt_sha256", None)
            stages[stage]["artifact_fields"] = []
        for stage in ["selection", "boltz_input"]:
            stages[stage].update(
                receipt=str(selection),
                checks={"approved": True, "case_ids": names},
                artifact_paths=[str(selection)],
                status_field="approved",
            )
        stages["generation"].update(
            receipt=cohort["accepted_generation"],
            checks={"accepted": True},
            artifact_paths=[cohort["accepted_generation"]],
            status_field="accepted",
        )
        stages["prediction"].update(
            receipt=upstream["dispatch_process"],
            checks={"exit_status": 0},
            artifact_paths=[upstream["native_prediction"]],
            status_field="exit_status",
        )
        stages["native_qc"].update(
            receipt=upstream["assessment"],
            checks={
                "physically_accepted": True,
                "chemical_QC_accepted": True,
                "candidate": candidate,
                "actual_seed": seed,
            },
            artifact_paths=[upstream["assessment"], upstream["native_prediction"]],
            status_field="physically_accepted",
        )
        basecases.append(oldcase)
        metadata.append(meta)
        configs[cid] = {
            "config": str(configpath),
            "gpu": config["minimizer_options"]["remote_amber"]["gpu_uuid"],
            "prepare_resource": f"violet:cpu_slot:{index % 2}",
        }
    write(
        HERE / "cohort_metadata.json",
        {
            "cases": metadata,
            "generation_observations": {
                "new_unique_designs": len(
                    {r["candidate"] for r in cases if r["candidate"] != "WT"}
                ),
                "new_native_budget": len(cases) - 2,
                "adopted_WT": 2,
                "mask": "explicit_per_candidate_profile",
                "core14_sampled_sequences": False,
            },
        },
    )
    write(HERE / "source_parents.json", parents)
    pins = dict(spec["source_sha256"])
    for p in [
        HERE / "cohort_metadata.json",
        HERE / "source_parents.json",
        Path(__file__).resolve(),
    ]:
        pins[str(p)] = digest(p)
    base = copy.deepcopy(oldplan)
    base.update(
        cases=basecases,
        authorized_case_ids=names,
        max_cases=len(cases),
        max_seconds=deadline - time.time(),
        input_sha256=basepins,
    )
    base["journal_command"][-1] = "continued96_downstream"
    spec.update(
        base_plan=base,
        source_sha256=pins,
        case_configs=configs,
        finish_deadline_unix=deadline - 1800,
        amber_finish_deadline_unix=deadline - 300,
        metrics_root=str(HERE / "metrics"),
        native_root=str(CAMPAIGN / "upstream/cases"),
        amber_root=str(HERE / "amber"),
        job_root=str(HERE / "jobs"),
        session_prefix="cont96",
        metrics_arguments=[
            "--cohort-manifest",
            str(HERE / "cohort_metadata.json"),
            "--parent-manifest",
            str(OLD / "parent_templates.json"),
            "--source-parents",
            str(HERE / "source_parents.json"),
        ],
    )
    spec["native_scoring_receipts"] = {
        r["identity"]: r["native_prediction"] for r in cases
    }
    # Native root is an explicit assembled view, retaining adoptedWT originals.
    native = HERE / "native"
    native.mkdir()
    for upstream in cases:
        (native / upstream["identity"]).symlink_to(
            upstream["work"], target_is_directory=True
        )
    spec["native_root"] = str(native)
    spec["project_root"] = str(Path(__file__).resolve().parent / "runtime")
    spec["source_sha256"].update(
        {str(p): digest(p) for p in Path(spec["project_root"]).rglob("*.py")}
    )
    for cid in [
        "WT_seed_2026113003",
        "WT_seed_2026113004",
    ]:
        amber = HERE / "amber" / cid
        amber.parent.mkdir(exist_ok=True)
        source = (
            OLD / "amber" / cid
            if cid.startswith("WT")
            else HERE.parent / "canary01/amber" / cid
        )
        amber.symlink_to(source, target_is_directory=True)
        score = HERE / "metrics/native_ipsae2" / cid
        score.parent.mkdir(parents=True, exist_ok=True)
        origin = (
            OLD / "metrics/native_ipsae2" / cid
            if cid.startswith("WT")
            else HERE.parent / "canary01/metrics/native_ipsae2" / cid
        )
        score.symlink_to(origin, target_is_directory=True)
    # Adopt the six accepted canary endpoints with their original receipts.
    canary = HERE.parent / "canary01"
    if HERE.name != "canary01":
        for upstream in cases:
            cid = upstream["identity"]
            if upstream["candidate"] not in {
                "continued_001",
                "continued_002",
                "continued_003",
            }:
                continue
            for destination, origin in [
                (HERE / "amber" / cid, canary / "amber" / cid),
                (
                    HERE / "configs" / f"{cid}.resolved.json",
                    canary / "configs" / f"{cid}.resolved.json",
                ),
            ]:
                destination.parent.mkdir(parents=True, exist_ok=True)
                destination.symlink_to(origin, target_is_directory=origin.is_dir())
    if HERE.name == "release01":
        for upstream in cases:
            if upstream["candidate"] in {
                "continued_001",
                "continued_002",
                "continued_003",
            }:
                cid = upstream["identity"]
                dest = HERE / "metrics/native_ipsae2" / cid
                dest.parent.mkdir(parents=True, exist_ok=True)
                dest.symlink_to(
                    HERE.parent / "canary01/metrics/native_ipsae2" / cid,
                    target_is_directory=True,
                )
    write(HERE / "builder_spec.json", spec)
    build_plan(spec, HERE / "plan.json")
    shutil.copytree(
        PILOT / "downstream/release05/controller_source", HERE / "controller_source"
    )
    write(
        HERE / "state/state.json",
        {
            "plan_sha256": digest(HERE / "plan.json"),
            "started_unix": time.time(),
            "cases": {},
            "process_completed": False,
            "claim_of_improved_activity": False,
            "status": "queued_behind_old51",
        },
    )
    write(
        HERE / "finite_manifest.json",
        {
            "case_ids": names,
            "native_new": len(cases) - 2,
            "WT_adopted": 2,
            "Amber_new_remaining_after_canary": len(cases) - 2,
            "overall_deadline_unix": deadline,
            "source_sha256": {
                str(p): digest(p) for p in (HERE / "controller_source").rglob("*.py")
            },
            "plan_sha256": digest(HERE / "plan.json"),
            "new_canary_receipt": str(
                HERE.parent / "canary01/comparison_acceptance.json"
            ),
            "old51_state": str(PILOT / "downstream/release05/state/state.json"),
            "target_phi_sign": 1,
            "md_authorized": False,
        },
    )


if __name__ == "__main__":
    main()
