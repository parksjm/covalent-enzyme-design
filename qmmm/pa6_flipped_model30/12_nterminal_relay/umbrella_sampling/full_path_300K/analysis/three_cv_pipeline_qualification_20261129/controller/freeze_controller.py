"""Freeze a separate52worker collector against exact latest122accepted observations."""

from __future__ import annotations

import hashlib
import json
from pathlib import Path
import shutil

ROOT = Path("/data/jpc/covalent-enzyme-design")
ANALYSIS = (
    ROOT
    / "qmmm/pa6_flipped_model30/12_nterminal_relay/umbrella_sampling/full_path_300K/analysis"
)
QUAL = ANALYSIS / "three_cv_pipeline_qualification_20261129"
CONTROLLER = QUAL / "controller"
RUN = CONTROLLER / "run_20261129"


def digest(path: Path) -> str:
    """Hash an exact immutable input file."""
    return hashlib.sha256(path.read_bytes()).hexdigest()


def read(path: Path) -> dict:
    """Read one required JSON record."""
    return json.loads(path.read_text())


def write(path: Path, value: dict) -> None:
    """Write a new authoritative JSON artifact."""
    path.write_text(json.dumps(value, indent=2) + "\n")


def main() -> None:
    """Freeze compact controller inputs without launching native calculations."""
    RUN.mkdir(exist_ok=False)
    source = RUN / "source"
    source.mkdir()
    for path in (CONTROLLER / "source").glob("*.py"):
        shutil.copyfile(path, source / path.name)
    shutil.copyfile(
        ROOT / "scripts/record_agent_action.py", source / "record_agent_action.py"
    )
    baseline = RUN / "baseline"
    baseline.mkdir()
    for name in ("sources.json", "weights.npz"):
        shutil.copyfile(
            ANALYSIS / "latest122_review_20261129_1424" / name, baseline / name
        )
    frozen_source = QUAL / "deployment/source_snapshot"
    source_manifest = read(QUAL / "deployment/source_manifest.json")
    if any(digest(Path(name)) != sha for name, sha in source_manifest.items()):
        raise ValueError("Production source snapshot changed")
    source_manifest.update({str(p): digest(p) for p in source.glob("*.py")})
    source_manifest[str(Path(__file__).resolve())] = digest(Path(__file__).resolve())
    write(RUN / "source_manifest.json", source_manifest)
    oldregistry = (
        ANALYSIS
        / "pmf_feature_diagnosis_20261129/sampling/sidecar/run_20261129/adopted_24worker_registry.json"
    )
    cohorts = read(oldregistry)["cohorts"]
    for cohort in cohorts:
        cohort["feature_names"] = ["q_acyl", "q_del"]
    joint = QUAL / "preparation/joint_controls/prepared.json"
    cohorts.append(
        dict(
            prepared=str(joint),
            sha256=digest(joint),
            workers=28,
            labels=[r["label"] for r in read(joint)["windows"]],
            feature_names=["q_acyl", "q_act", "q_del"],
        )
    )
    registry = dict(
        expected_workers=52,
        cohorts=cohorts,
        baseline_sha256={
            name: digest(baseline / name) for name in ("sources.json", "weights.npz")
        },
    )
    write(RUN / "registry.json", registry)
    analysis_gate = QUAL / "analysis/acceptance.json"
    gates_by_host = {
        "verbena": [
            (QUAL / "runtime/crosshost_acceptance.json", "passed"),
            (QUAL / "runtime/canary_acceptance.json", "passed"),
        ],
        "azalea": [
            (QUAL / "runtime_azalea/acceptance.json", "qualified"),
            (QUAL / "runtime_azalea_canaries/host_ready.json", "intended_host_ready"),
        ],
        "bsd-a100": [
            (QUAL / "runtime_bsd_a100/acceptance.json", "qualified"),
            (QUAL / "runtime_bsd_a100/canary_acceptance.json", "passed"),
        ],
    }

    def gates(host: str) -> list[dict]:
        return [
            dict(path=str(p), sha256=digest(p), required_fields={field: True})
            for p, field in [
                (analysis_gate, "analysis_pipeline_qualified"),
                *gates_by_host[host],
            ]
        ]

    def ssh(host: str) -> list[str]:
        known = (
            ROOT / "provenance/hosts/verbena_known_hosts"
            if host == "verbena"
            else Path("/home/jpc/.ssh/known_hosts")
        )
        return [
            "-i",
            "/home/jpc/.ssh/id_ed25519_aster",
            "-o",
            "BatchMode=yes",
            "-o",
            "ConnectTimeout=30",
            "-o",
            "StrictHostKeyChecking=yes",
            "-o",
            f"UserKnownHostsFile={known}",
        ]

    deployments = []
    for cohort in cohorts[:-1]:
        deployments.append(
            dict(
                host="azalea",
                ssh_args=ssh("azalea"),
                local_prepared=cohort["prepared"],
                remote_prepared=cohort["prepared"],
                remote_snapshot=cohort["prepared"],
                remote_sha256=cohort["sha256"],
                labels=cohort["labels"],
                gates=gates("azalea"),
            )
        )
    assignment_pins = {}
    for host in ("verbena", "azalea", "bsd-a100"):
        folder = QUAL / "deployment" / host
        assignment = read(folder / "assignment.json")
        snapshot = folder / "prepared.json"
        if digest(snapshot) != assignment["sha256"]:
            raise ValueError("Deployment assignment/config hash mismatch")
        assignment_pins[str(folder / "assignment.json")] = digest(
            folder / "assignment.json"
        )
        deployments.append(
            dict(
                host=host,
                ssh_args=ssh(host),
                local_prepared=str(joint),
                remote_prepared=assignment["remote_prepared"],
                remote_snapshot=str(snapshot),
                remote_sha256=assignment["sha256"],
                labels=assignment["labels"],
                gates=gates(host),
            )
        )
    pins = {
        **source_manifest,
        **assignment_pins,
        str(RUN / "source_manifest.json"): digest(RUN / "source_manifest.json"),
        str(RUN / "registry.json"): digest(RUN / "registry.json"),
    }
    pins.update(
        {
            str(baseline / name): digest(baseline / name)
            for name in ("sources.json", "weights.npz")
        }
    )
    for cohort in cohorts:
        pins[cohort["prepared"]] = cohort["sha256"]
    for dep in deployments:
        pins[dep["remote_snapshot"]] = dep["remote_sha256"]
        for gate in dep["gates"]:
            pins[gate["path"]] = gate["sha256"]
    config = dict(
        registry=str(RUN / "registry.json"),
        frozen=str(baseline),
        baseline_scope={"histories": 122, "frames": 139200},
        output=str(RUN / "results"),
        poll_seconds=300,
        deadline_hours=72,
        pinned_sha256=pins,
        deployments=deployments,
        journal={
            "script": str(source / "record_agent_action.py"),
            "log": str(ROOT / "output_agent_actions/20261021.jsonl"),
            "agent": "joint_return_controller",
        },
    )
    write(RUN / "config.json", config)
    write(
        RUN / "launch_spec.json",
        dict(
            session="relay_joint_return52_20261129",
            launcher=str(frozen_source / "scripts/run_nyl12_job.py"),
            python=str(ROOT / ".venv/bin/python"),
            cwd=str(ROOT),
            job=str(RUN / "job"),
            config=str(RUN / "config.json"),
            monitor=str(source / "joint_return_monitor.py"),
            environment={
                "PYTHONPATH": f"{source}:{frozen_source / 'src'}",
                "OMP_NUM_THREADS": "1",
                "OPENBLAS_NUM_THREADS": "1",
                "MKL_NUM_THREADS": "1",
                "NUMEXPR_NUM_THREADS": "1",
            },
        ),
    )


if __name__ == "__main__":
    main()
