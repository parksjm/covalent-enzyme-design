"""Validate explicit, finite design pipeline plans and scientific receipts."""

from __future__ import annotations

import hashlib
import json
from pathlib import Path
from typing import Any

from sweep_cache import verify_input_hashes

STAGES = (
    "generation",
    "selection",
    "boltz_input",
    "prediction",
    "native_qc",
    "canonicalization",
    "amber",
    "endpoint_qc",
    "ipsae2",
    "metrics",
    "inspection",
)
DEPENDENCIES = {
    "generation": (),
    "selection": ("generation",),
    "boltz_input": ("selection",),
    "prediction": ("boltz_input",),
    "native_qc": ("prediction",),
    "canonicalization": ("native_qc",),
    "amber": ("canonicalization",),
    "endpoint_qc": ("amber",),
    "ipsae2": ("native_qc",),
    "metrics": ("endpoint_qc",),
    "inspection": STAGES[:-1],
}


def digest(path: str | Path) -> str:
    """Return a file's SHA-256 identity, failing on missing files."""
    with Path(path).open("rb") as stream:
        return hashlib.file_digest(stream, "sha256").hexdigest()


def read_json(path: str | Path) -> dict[str, Any]:
    """Read a required JSON object."""
    value = json.loads(Path(path).read_text())
    if not isinstance(value, dict):
        raise ValueError(f"Expected JSON object: {path}")
    return value


def verify_hashes(hashes: dict[str, str]) -> None:
    """Reject changed pinned sources or inputs."""
    for path, expected in hashes.items():
        if digest(path) != expected:
            raise ValueError(f"Hash mismatch: {path}")


def field(value: dict[str, Any], dotted: str) -> Any:
    """Read a required dotted receipt field without implicit defaults."""
    result: Any = value
    for key in dotted.split("."):
        result = result[key]
    return result


def validate_plan(plan: dict[str, Any]) -> None:
    """Require an explicit authorized finite cohort and complete stage graph.

    Every expensive engine command must invoke an existing tmux launcher. A
    receipt-only stage adopts existing work and never starts another process.
    """
    if plan["schema_version"] != 1 or plan["approved_for_execution"] is not True:
        raise ValueError("Explicit schema-1 execution approval required")
    if plan["target_phi_sign"] != 1 or plan["md_authorized"] is not False:
        raise ValueError("Positive phi and no MD are required")
    cases = plan["cases"]
    names = [case["case_id"] for case in cases]
    if not names or len(names) != len(set(names)):
        raise ValueError("Unique nonempty finite case cohort required")
    if (
        plan["authorized_case_ids"] != names
        or plan["max_cases"] != len(cases)
        or plan["max_seconds"] <= 0
    ):
        raise ValueError("Exact finite case and time budgets required")
    if not plan["input_sha256"] or not plan["journal_command"]:
        raise ValueError("Pinned inputs and journal command required")
    verify_input_hashes(plan["input_sha256"])
    for case in cases:
        name = case["case_id"]
        if Path(name).name != name or name in {".", ".."}:
            raise ValueError("case_id must be a descriptive single directory name")
        if set(case["stages"]) != set(STAGES):
            raise ValueError(f"Every case requires all stages: {name}")
        for stage_name, stage in case["stages"].items():
            for gate in stage.get("requires_case_stages", []):
                if gate["case_id"] not in names or gate["stage"] not in STAGES:
                    raise ValueError("Unknown explicit paired-control gate")
                if gate["case_id"] == name:
                    raise ValueError("Paired-control gate must reference another case")
            if "launch_deadline_unix" in stage and stage["launch_deadline_unix"] <= 0:
                raise ValueError("Explicit positive stage-launch deadline required")
            if not Path(stage["receipt"]).is_absolute() or not (
                stage["checks"] or stage.get("allowed_checks")
            ):
                raise ValueError(
                    "Absolute receipt and explicit success checks required"
                )
            if stage_name == "selection":
                if (
                    stage["checks"].get("approved") is not True
                    or stage["checks"].get("case_ids") != names
                ):
                    raise ValueError("Selection must approve exactly the finite cohort")
            if (
                stage_name == "native_qc"
                and stage["checks"].get("accepted") is not True
                and stage["checks"].get("physically_accepted") is not True
            ):
                raise ValueError(
                    "Native QC requires accepted=true or physically_accepted=true"
                )
            if not stage["input_sha256"]:
                raise ValueError("Every stage requires pinned source/input provenance")
            verify_input_hashes(stage["input_sha256"])
            if "command" in stage:
                if not stage["command"] or stage["timeout_seconds"] <= 0:
                    raise ValueError("Explicit command and timeout required")
                if stage_name in {"generation", "prediction", "amber"}:
                    if stage["execution_kind"] != "tmux_launcher":
                        raise ValueError("Scientific engines require a tmux launcher")


def inspect_receipt(stage: dict[str, Any]) -> dict[str, Any] | None:
    """Validate a completed receipt and its mandatory hashed output artifacts.

    Process, physicality, force convergence and design tier remain separate
    receipt fields. Only explicitly declared checks gate downstream stages.
    """
    verify_input_hashes(stage["input_sha256"])
    path = Path(stage["receipt"])
    if not path.exists():
        return None
    if "receipt_sha256" in stage and digest(path) != stage["receipt_sha256"]:
        raise ValueError(f"Receipt hash mismatch: {path}")
    value = read_json(path)
    if field(value, stage["status_field"]) in stage["pending_values"]:
        return None
    if any(
        all(field(value, key) == expected for key, expected in match.items())
        for match in stage.get("pending_matches", [])
    ):
        return None
    for key, expected in stage["checks"].items():
        if field(value, key) != expected:
            raise ValueError(f"Receipt gate failed: {path}: {key}")
    for key, allowed in stage.get("allowed_checks", {}).items():
        if field(value, key) not in allowed:
            raise ValueError(f"Receipt allowed-value gate failed: {path}: {key}")
    artifacts = {}
    for key in stage["artifact_fields"]:
        artifact = field(value, key)
        verify_hashes({artifact["path"]: artifact["sha256"]})
        artifacts[artifact["path"]] = artifact["sha256"]
    for raw in stage.get("artifact_paths", []):
        artifacts[raw] = digest(raw)
    if not artifacts:
        raise ValueError(f"Receipt lacks required output artifact evidence: {path}")
    return {
        "receipt": str(path),
        "receipt_sha256": digest(path),
        "artifacts": artifacts,
        "scientific_receipt_path": str(path),
    }


def write_terminal_case_manifest(
    plan: dict[str, Any],
    state: dict[str, Any],
    path: Path,
) -> None:
    """Publish explicit cohort failures so final reporting cannot await absent data."""
    cases = []
    for case in plan["cases"]:
        stages = state["cases"][case["case_id"]]
        failures = {
            name: row
            for name, row in stages.items()
            if name not in {"metrics", "inspection"}
            and row["status"] in {"failed", "blocked"}
        }
        cases.append(
            {
                "case_id": case["case_id"],
                "status": "failed" if failures else "completed",
                "failures": failures,
                "error": json.dumps(failures) if failures else None,
                "execution_states": {
                    name: row["status"]
                    for name, row in stages.items()
                    if name not in {"metrics", "inspection"}
                },
                "cutoff_snapshot": state.get("budget_exhausted", False),
            }
        )
    path.parent.mkdir(parents=True, exist_ok=True)
    with path.open("x") as stream:
        json.dump({"cases": cases}, stream, indent=2, allow_nan=False)
        stream.write("\n")
