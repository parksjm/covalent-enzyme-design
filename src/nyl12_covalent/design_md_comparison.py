"""Independent, source-pinned comparison of qualified all-amide MD geometry."""

from __future__ import annotations

from collections import defaultdict
import hashlib
import json
import math
from pathlib import Path
import statistics
from typing import Any

from .matched_wt_occupancy import block_index
from .negative_amide_gate import evaluate_signed_amide_gate

SITES = ("AE", "BF", "CG", "DH")
PROTOCOL_KEYS = {
    "protonation",
    "temperature_K",
    "force_field",
    "parameter_release",
    "integrator",
    "solvent",
    "restraints",
    "production_protocol",
    "geometry_method",
    "mapping_contract",
    "equilibration_ps",
}
METRICS = ("tier_a", "tier_b_exclusive", "tier_a_or_b", "native_diagnostic")


def digest(path: Path) -> str:
    """Hash one retained input file.

    Args:
        path: Existing input path.

    Returns:
        SHA256 digest.
    """
    value = hashlib.sha256()
    with path.open("rb") as stream:
        for part in iter(lambda: stream.read(1024 * 1024), b""):
            value.update(part)
    return value.hexdigest()


def _artifact(record: dict[str, Any]) -> Path:
    path = Path(record["path"])
    if not path.is_absolute() or digest(path) != record["sha256"]:
        raise ValueError(f"Missing absolute path or input hash mismatch: {path}")
    return path


def _positive(value: Any) -> float:
    number = float(value)
    if not math.isfinite(number) or number <= 0:
        raise ValueError("Require a finite positive sampling value")
    return number


def validate_manifest(manifest: dict[str, Any]) -> list[dict[str, Any]]:
    """Validate scientific comparability and every retained evidence pin.

    Args:
        manifest: Schema-1 comparison manifest with WT and design replicas.

    Returns:
        Verified replica input records, without reading their geometry frames.

    Raises:
        ValueError: Evidence, independent replicas or matched protocols differ.
    """
    if manifest["schema_version"] != 1 or type(manifest["target_phi_sign"]) is not int:
        raise ValueError("Require schema 1 and integer target_phi_sign")
    if manifest["target_phi_sign"] != 1:
        raise ValueError("Approved positive phi (+1) required")
    reference = json.loads(_artifact(manifest["approved_reference"]).read_text())
    if reference["target_phi_sign"] != 1:
        raise ValueError("Reference does not approve positive phi")
    protocol = manifest["protocol"]
    if set(protocol) != PROTOCOL_KEYS or any(
        value in (None, "", {}) for value in protocol.values()
    ):
        raise ValueError("Require explicit complete scientific protocol")
    _positive(protocol["temperature_K"])
    if manifest["native_thr_role"] != "diagnostic_only":
        raise ValueError("Native Thr must remain diagnostic")
    dt = _positive(manifest["dt_ps"])
    if type(manifest["frames"]) is not int or manifest["frames"] < 2:
        raise ValueError("At least two production frames required")
    if (
        not math.isfinite(float(manifest["first_time_ps"]))
        or manifest["first_time_ps"] < dt
    ):
        raise ValueError("Production times must exclude preparation and start >= dt")
    replicas = manifest["replicas"]
    names, paths, seeds = set(), set(), defaultdict(set)
    trajectories: set[str] = set()
    for replica in replicas:
        name, cohort, seed = replica["name"], replica["cohort"], replica["seed"]
        if not name or name in names or not cohort or type(seed) is not int:
            raise ValueError(
                "Require unique names, cohort and integer independent seed"
            )
        if seed in seeds[cohort]:
            raise ValueError("Duplicate seed within cohort")
        names.add(name)
        seeds[cohort].add(seed)
        geometry = _artifact(replica["geometry"])
        if geometry in paths:
            raise ValueError("Replicas cannot reuse the same geometry file")
        paths.add(geometry)
        receipt = json.loads(_artifact(replica["qualification"]).read_text())
        expected = {
            "scientific_acceptance": True,
            "all_four_ligands": True,
            "all_internal_amides": True,
            "periodic_imaging_validated": True,
            "mapping_validated": True,
            "native_thr_role": "diagnostic_only",
            "protocol": protocol,
            "seed": seed,
            "target_phi_sign": 1,
            "geometry": replica["geometry"],
            "approved_reference": manifest["approved_reference"],
        }
        if any(receipt.get(key) != value for key, value in expected.items()):
            raise ValueError(f"Unqualified or mismatched geometry: {name}")
        required = {
            "topology",
            "atom_mapping",
            "source_graph",
            "trajectory",
            "producer_source",
        }
        if not required.issubset(receipt["evidence"]):
            raise ValueError("Missing trajectory/mapping/graph/producer evidence")
        for record in receipt["evidence"]["trajectory"]:
            if record["sha256"] in trajectories:
                raise ValueError("Independent replicas cannot reuse trajectory content")
            trajectories.add(record["sha256"])
        for records in receipt["evidence"].values():
            if not records:
                raise ValueError("Empty qualification evidence list")
            for record in records:
                _artifact(record)
        if not receipt["producer_argv"]:
            raise ValueError("Missing exact geometry producer command")
    if "WT" not in seeds or len(seeds) < 2 or len(seeds["WT"]) < 2:
        raise ValueError("Require WT and design cohorts with >=2 independent replicas")
    if any(value != seeds["WT"] for value in seeds.values()):
        raise ValueError("Cohorts must have matched independent seed sets")
    return replicas


def _mean(records: list[dict[str, float]]) -> dict[str, float]:
    return {key: statistics.mean(row[key] for row in records) for key in METRICS}


def analyze_replica(
    replica: dict[str, Any], manifest: dict[str, Any]
) -> dict[str, Any]:
    """Assign all amides per frame and summarize sites nested within one replica.

    Args:
        replica: Verified per-replica geometry descriptor.
        manifest: Validated matched comparison settings.

    Returns:
        Per-site occupancies, replica averages and chronological block fractions.
    """
    sites: dict[str, list[dict[str, float]]] = defaultdict(list)
    blocks: dict[int, list[dict[str, float]]] = defaultdict(list)
    count = 0
    with Path(replica["geometry"]["path"]).open() as stream:
        for count, line in enumerate(stream, 1):
            if count > manifest["frames"]:
                raise ValueError("Production horizon exceeds manifest")
            frame = json.loads(line)
            expected = manifest["first_time_ps"] + (count - 1) * manifest["dt_ps"]
            if not math.isclose(
                float(frame["time_ps"]), expected, abs_tol=1e-6, rel_tol=0
            ):
                raise ValueError("Missing, reordered or mismatched production times")
            rows = frame["rows"]
            gate = evaluate_signed_amide_gate(rows, target_phi_sign=1)
            frame_values = []
            for site, assigned in zip(SITES, gate["assigned"], strict=True):
                native = {row["native_pass"] for row in rows if row["site"] == site}
                if len(native) != 1 or any(type(value) is not bool for value in native):
                    raise ValueError(
                        "Require consistent boolean native diagnostic per site"
                    )
                tier = assigned["tier"] if assigned else "reject"
                value = dict(
                    zip(
                        METRICS,
                        (
                            float(tier == "A"),
                            float(tier == "B"),
                            float(tier in {"A", "B"}),
                            float(native.pop()),
                        ),
                        strict=True,
                    )
                )
                sites[site].append(value)
                frame_values.append(value)
            # Sites remain nested: each frame contributes one four-site mean.
            production_time = (
                manifest["first_time_ps"] + (count - 1) * manifest["dt_ps"]
            )
            block = block_index(
                round(production_time / manifest["dt_ps"]), manifest["dt_ps"]
            )
            blocks[block].append(_mean(frame_values))
    if count != manifest["frames"]:
        raise ValueError("Production horizon does not match manifest")
    return {
        "name": replica["name"],
        "cohort": replica["cohort"],
        "seed": replica["seed"],
        "frames": count,
        "sites": {site: _mean(values) for site, values in sites.items()},
        "observables": _mean([_mean(values) for values in sites.values()]),
        "blocks_10ns": {
            str(key): {"frames": len(values), **_mean(values)}
            for key, values in blocks.items()
        },
        "halves": {
            label: _mean([_mean(values[part]) for values in sites.values()])
            for label, part in (
                ("first", slice(0, count // 2)),
                ("second", slice(count // 2, None)),
            )
        },
    }


def compare(manifest: dict[str, Any]) -> dict[str, Any]:
    """Compare matched independent replicas with WT using descriptive spread.

    Args:
        manifest: Complete comparison manifest.

    Returns:
        Source-pinned occupancies, between-replica spread and matched-seed deltas.
    """
    replicas = [
        analyze_replica(replica, manifest) for replica in validate_manifest(manifest)
    ]
    cohorts = {}
    wt = {r["seed"]: r for r in replicas if r["cohort"] == "WT"}
    for cohort in sorted({r["cohort"] for r in replicas}):
        selected = [r for r in replicas if r["cohort"] == cohort]
        observables = {}
        for key in METRICS:
            values = [r["observables"][key] for r in selected]
            deltas = [
                r["observables"][key] - wt[r["seed"]]["observables"][key]
                for r in selected
            ]
            observables[key] = {
                "mean": statistics.mean(values),
                "sample_sd": statistics.stdev(values),
                "min": min(values),
                "max": max(values),
                "matched_seed_delta_mean": statistics.mean(deltas),
                "matched_seed_delta_sd": statistics.stdev(deltas),
            }
        cohorts[cohort] = {
            "independent_replicas": len(selected),
            "observables": observables,
        }
    # Recheck all pins to catch inputs changed during the read.
    validate_manifest(manifest)
    return {
        "numbering_definitions": {
            "biological_canonical": "Precursor residue numbering: catalytic Thr233; Asp272 and Asp274.",
            "internal_atom_keys": "Evaluator alpha chains A-D use 1-232; beta chains E-H use normalized local 1-96, equal to precursor canonical residue minus 232. Local beta1=Thr233; beta40=Asp272; beta42=Asp274.",
            "sites": "AE=A(alpha)+E(beta); BF=B+F; CG=C+G; DH=D+H. These are physical sites nested within one replica.",
            "topology_indices": "Explicit topology residue_index1 descriptors are independent of biological and evaluator numbering; no residue929 assumption.",
        },
        "manifest": manifest,
        "replicas": replicas,
        "cohorts": cohorts,
        "interpretation": "Positive-phi assigned Tier A/B geometric occupancy; native Thr diagnostic only. Sites and frames are correlated, not independent replicas. Sample SD/range describe replica spread, not confidence intervals. Blocks/halves describe persistence, not sampling convergence, affinity, kinetics or barrier improvement.",
    }
