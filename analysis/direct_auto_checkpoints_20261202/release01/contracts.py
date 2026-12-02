"""Explicit immutable checkpoint contracts for DIRECT compact analyses."""

from __future__ import annotations

import hashlib
import json
import os
from pathlib import Path
from typing import Any

HORIZONS = tuple(range(60, 101, 5))
DEADLINE = "2026-12-04T13:23:07+00:00"
BASE = Path(__file__).resolve().parent
ROOT = Path("/data/jpc/covalent-enzyme-design")
CAMPAIGN = (
    ROOT
    / "qmmm/pa6_flipped_model30/05_neutral_reaction_path/07_dimer_ts_img07_img08_seed_20261113/irc_0K/new_neb/trace_seed_25img_step005_max4000_20261113/umbrella_sampling"
)
CONTROL = CAMPAIGN / "continuation_100ps_20261201"


def digest(path: Path) -> str:
    """Hash one file in bounded memory."""
    h = hashlib.sha256()
    with path.open("rb") as handle:
        for chunk in iter(lambda: handle.read(1024 * 1024), b""):
            h.update(chunk)
    return h.hexdigest()


def write(path: Path, value: Any) -> None:
    """Atomically publish one JSON state."""
    temporary = path.with_name(path.name + ".temporary")
    temporary.write_text(json.dumps(value, indent=2, allow_nan=False) + "\n")
    os.replace(temporary, path)


def verify_release() -> dict[str, str]:
    """Reject modified frozen dependencies before any work."""
    pins = json.loads((BASE / "source_pins.json").read_text())
    for name, sha in pins.items():
        if digest(BASE / name) != sha:
            raise ValueError(f"Frozen source changed: {name}")
    return pins


def plan_contract(control: Path = CONTROL) -> dict[str, Any]:
    """Verify exact continuation and parent identities without reading trajectories."""
    p = control / "plan.json"
    plan = json.loads(p.read_text())
    if digest(p) != (control / "plan.sha256").read_text().strip():
        raise ValueError("Native100 plan digest differs")
    parent = Path(plan["parent_plan"])
    if digest(parent) != plan["parent_plan_sha256"]:
        raise ValueError("Parent60 plan digest differs")
    if (
        Path(plan["control_dir"]) != control
        or Path(plan["augmentation_root"]) != control / "augmented"
    ):
        raise ValueError("Unapproved isolated output paths")
    for name, sha in plan["source_sha256"].items():
        if digest(Path(name)) != sha:
            raise ValueError(f"Pinned native source changed: {name}")
    return plan


def ready(horizon: int, plan: dict[str, Any]) -> bool:
    """Require all63 histories, accepted stages and completed compact exports."""
    if horizon not in HORIZONS:
        raise ValueError("Explicit horizon must be60,65,...100")
    selected = [x for x in plan["stages"] if x["block"] <= horizon // 5]
    if len(selected) != 63 * (horizon // 5 - 6):
        raise ValueError("Plan does not cover exactly63 complete histories")
    waiting = False
    for row in selected:
        stage = Path(row["stage"])
        expected = (
            CAMPAIGN / row["window"] / row["label"]
            if row["block"] <= 12
            else CONTROL / "native" / row["window"] / row["label"]
        )
        if stage != expected:
            raise ValueError(f"Native stage mapping differs: {stage}")
        marker = stage / "continuation_status.json"
        if not marker.exists():
            waiting = True
            continue
        status = json.loads(marker.read_text())["status"]
        if status == "running":
            waiting = True
            continue
        if status != "accepted":
            raise ValueError(f"Failed native stage: {stage}: {status}")
        postprocess = stage / "postprocess.json"
        if (
            postprocess.exists()
            and json.loads(postprocess.read_text())["status"] == "failed"
        ):
            raise ValueError(f"Failed native postprocessing: {stage}")
        augmented = (
            CAMPAIGN / "analysis/fixed_burnin_20261126/augmented"
            if row["block"] <= 12
            else CONTROL / "augmented"
        )
        if not (
            augmented / row["window"] / row["label"] / "augmentation.json"
        ).exists():
            waiting = True
    return not waiting


def verify_bundle(bundle: Path) -> dict[str, str]:
    """Validate every compact payload against its export manifest."""
    manifest = json.loads((bundle / "manifest.json").read_text())
    if set(manifest) != {
        "metadata.json",
        "values.npz",
        "export_acceptance.json",
        "parity_point.json",
    }:
        raise ValueError("Unexpected compact payload closure")
    for name, sha in manifest.items():
        if digest(bundle / name) != sha:
            raise ValueError(f"Compact payload changed: {name}")
    proof = json.loads((bundle / "export_acceptance.json").read_text())
    if (
        not proof["native_validation_passed"]
        or proof["histories"] != 63
        or proof["horizon_ps"] not in HORIZONS
    ):
        raise ValueError("Compact export native gate failed")
    return manifest
