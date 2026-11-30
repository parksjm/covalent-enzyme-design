"""Summarize the bounded Nyl12 pilot without exposing candidate sequences."""

from __future__ import annotations

import argparse
from collections import Counter, defaultdict
from datetime import datetime, timezone
import json
from pathlib import Path
from typing import Any

DEFAULT_CAMPAIGN = (
    Path(__file__).resolve().parents[1] / "design/nyl12_tail_pilot_20261129"
)


def read_object(path: Path, *, required: bool = False) -> dict[str, Any]:
    """Read a JSON object, representing an absent optional artifact as pending."""
    if not path.exists() and not required:
        return {"status": "pending", "artifact_missing": True}
    value = json.loads(path.read_text())
    if not isinstance(value, dict):
        raise ValueError(f"Expected JSON object: {path}")
    return value


def summarize(campaign: Path) -> dict[str, Any]:
    """Return aggregate native/Amber evidence and explicit pending process states.

    Args:
        campaign: Explicit campaign directory containing upstream/downstream releases.

    Returns:
        Sequence-free JSON-compatible status, grouped by generation profile.
    """
    upstream = campaign / "upstream"
    downstream = campaign / "downstream/release03"
    artifacts = campaign / "downstream/release02"
    release = read_object(upstream / "cohort_release02.json", required=True)
    metadata = read_object(artifacts / "cohort_metadata.json", required=True)
    cases = release["cases"]
    names = [row["identity"] for row in cases]
    if len(names) != len(set(names)) or len(names) > 98:
        raise ValueError("Duplicate cases or cohort exceeds 98-case authorization")
    attrs = {row["case_id"]: row for row in metadata["cases"]}
    if len(attrs) != len(metadata["cases"]) or set(attrs) != set(names):
        raise ValueError("Cohort metadata differs from authorized source cases")
    state = read_object(downstream / "state/state.json")
    states = state.get("cases", {})
    if not isinstance(states, dict) or not set(states) <= set(names):
        raise ValueError("Downstream state contains invalid source cases")
    stages = {
        name: Counter()
        for name in (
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
    }
    arms: dict[str, Counter[str]] = defaultdict(Counter)
    totals: Counter[str] = Counter()
    for row in cases:
        name = row["identity"]
        native = read_object(Path(row["native_prediction"]))
        qc = read_object(Path(row["assessment"]))
        amber = read_object(artifacts / "amber" / name / "scientific_acceptance.json")
        for receipt in (native, qc):
            if not receipt.get("artifact_missing") and (
                receipt["candidate"] != row["candidate"]
                or receipt["actual_seed"] != row["seed"]
            ):
                raise ValueError(f"Receipt identity differs: {name}")
        counts = Counter(cases=1)
        counts["native_completed"] = int(native.get("exit_status") == 0)
        counts["native_failed"] = int(native.get("exit_status") not in (None, 0))
        counts["native_pending"] = int(native.get("exit_status") is None)
        counts["native_qc_pending"] = int(qc.get("artifact_missing", False))
        counts["native_qc_pass"] = int(qc.get("physically_accepted") is True)
        counts["native_qc_reject"] = int(qc.get("physically_accepted") is False)
        assigned = qc.get("positive_phi_AB_assigned")
        counts["positive_AB_sites"] = 0 if assigned is None else assigned
        counts["Amber_completed"] = int(not amber.get("artifact_missing", False))
        counts["Amber_pending"] = int(amber.get("artifact_missing", False))
        counts["Amber_force_converged"] = int(amber.get("force_converged") is True)
        counts["Amber_chemical_accepted"] = int(
            amber.get("chemical_after_accepted") is True
        )
        totals.update(counts)
        profiles = attrs[name]["profile_ids"] or ["WT"]
        for profile in profiles:
            arms[profile].update(counts)
        for stage, detail in states.get(name, {}).items():
            if stage not in stages:
                raise ValueError(f"Unknown downstream stage: {stage}")
            stages[stage][detail["status"]] += 1
    for counts in stages.values():
        counts["pending_unobserved"] += len(names) - sum(counts.values())
    wt = [row for row in cases if row["candidate"] == "WT"]
    return {
        "observed_utc": datetime.now(timezone.utc).isoformat(),
        "campaign": str(campaign.resolve()),
        "prediction_cutoff": release["prediction_cutoff"],
        "drain_cutoff": "2026-11-30T12:20:00+00:00",
        "upstream_job": {
            k: v
            for k, v in read_object(upstream / "controller_job02/status.json").items()
            if k
            in {"status", "exit_status", "started_utc", "ended_utc", "artifact_missing"}
        },
        "upstream_state": read_object(Path(release["run"]) / "status.json").get(
            "status"
        ),
        "upstream_terminal": read_object(Path(release["run"]) / "terminal.json").get(
            "status"
        ),
        "downstream_state": state.get("status"),
        "downstream_release": str(downstream),
        "Amber_artifact_release": str(artifacts),
        "totals": dict(totals),
        "by_arm": {key: dict(value) for key, value in sorted(arms.items())},
        "stage_counts": {key: dict(value) for key, value in sorted(stages.items())},
        "generation_observations": metadata.get("generation_observations", {}),
        "WT_proofs": {
            row["identity"]: {
                "native_qc": row["assessment"],
                "Amber": str(
                    artifacts / "amber" / row["identity"] / "scientific_acceptance.json"
                ),
            }
            for row in wt
        },
        "final_metrics": str(artifacts / "metrics/final_full_metrics.json"),
        "arm_counts_note": "Multi-profile genotypes contribute to each recorded arm.",
    }


def main() -> None:
    """Print compact public JSON and optionally save the identical observation."""
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--campaign", type=Path, default=DEFAULT_CAMPAIGN)
    parser.add_argument("--output", type=Path)
    args = parser.parse_args()
    result = json.dumps(summarize(args.campaign), indent=2, sort_keys=True) + "\n"
    if args.output:
        args.output.write_text(result)
    print(result, end="")


if __name__ == "__main__":
    main()
