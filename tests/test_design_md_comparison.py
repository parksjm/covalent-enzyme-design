"""Independent replicas, assignment signs and strict provenance acceptance."""

from __future__ import annotations

import copy
import json
from pathlib import Path

import pytest

from nyl12_covalent.design_md_comparison import (
    METRICS,
    PROTOCOL_KEYS,
    SITES,
    analyze_replica,
    compare,
    digest,
    validate_manifest,
)


def artifact(path: Path, value: object) -> dict:
    """Write one isolated retained fixture artifact."""
    path.write_text(json.dumps(value))
    return {"path": str(path), "sha256": digest(path)}


def frame(time: float, positive: bool = True) -> dict:
    """Build exhaustive rows with shared-ligand competition and opposite signs."""
    rows = []
    for site in SITES:
        for ligand in "IJKL":
            for amide in range(3):
                rows.append(
                    {
                        "site": site,
                        "ligand": ligand,
                        "carbonyl_c": f"C{amide}",
                        "carbonyl_o": f"O{amide}",
                        "leaving_n": f"N{amide}",
                        "d1": 3.0,
                        "tier": "A" if amide == 0 and ligand == "I" else "B",
                        "herschlag_phi": 90.0 if positive else -90.0,
                        "native_pass": False,
                    }
                )
    return {"time_ps": time, "rows": rows}


@pytest.fixture()
def manifest(tmp_path: Path) -> dict:
    """Create source-pinned WT/design matched independent-replica evidence."""
    reference = artifact(tmp_path / "reference.json", {"target_phi_sign": 1})
    evidence = artifact(tmp_path / "retained.json", {"accepted": True})
    protocol = dict.fromkeys(PROTOCOL_KEYS, "explicit-qualified-release")
    protocol["temperature_K"] = 300
    result = {
        "schema_version": 1,
        "target_phi_sign": 1,
        "approved_reference": reference,
        "protocol": protocol,
        "native_thr_role": "diagnostic_only",
        "dt_ps": 5000,
        "first_time_ps": 5000,
        "frames": 4,
        "replicas": [],
    }
    for cohort in ("WT", "design"):
        for seed in (1, 2):
            name = f"{cohort}_{seed}"
            geometry = tmp_path / f"{name}.jsonl"
            geometry.write_text(
                "".join(
                    json.dumps(frame(t, cohort == "design" or t <= 10000)) + "\n"
                    for t in (5000, 10000, 15000, 20000)
                )
            )
            descriptor = {"path": str(geometry), "sha256": digest(geometry)}
            receipt = {
                "scientific_acceptance": True,
                "all_four_ligands": True,
                "all_internal_amides": True,
                "periodic_imaging_validated": True,
                "mapping_validated": True,
                "native_thr_role": "diagnostic_only",
                "protocol": protocol,
                "seed": seed,
                "target_phi_sign": 1,
                "geometry": descriptor,
                "approved_reference": reference,
                "producer_argv": ["qualified-producer"],
                "evidence": {
                    key: [evidence]
                    for key in (
                        "topology",
                        "atom_mapping",
                        "source_graph",
                        "trajectory",
                        "producer_source",
                    )
                },
            }
            receipt["evidence"]["trajectory"] = [
                artifact(tmp_path / f"{name}_trajectory.json", {"replica": name})
            ]
            result["replicas"].append(
                {
                    "name": name,
                    "cohort": cohort,
                    "seed": seed,
                    "geometry": descriptor,
                    "qualification": artifact(
                        tmp_path / f"{name}_receipt.json", receipt
                    ),
                }
            )
    return result


def test_comparison_nested_sites_positive_phi_persistence(manifest: dict) -> None:
    result = compare(manifest)
    wt = result["cohorts"]["WT"]
    design = result["cohorts"]["design"]
    assert wt["independent_replicas"] == 2
    assert wt["observables"]["tier_a_or_b"]["mean"] == 0.5
    assert design["observables"]["tier_a_or_b"]["matched_seed_delta_mean"] == 0.5
    assert design["observables"]["native_diagnostic"]["mean"] == 0
    replica = result["replicas"][0]
    assert replica["halves"]["first"]["tier_a_or_b"] == 1
    assert replica["halves"]["second"]["tier_a_or_b"] == 0
    assert replica["blocks_10ns"]["1"]["frames"] == 2
    assert sum(r["tier_a"] for r in replica["sites"].values()) == 0.5
    assert set(replica["observables"]) == set(METRICS)


@pytest.mark.parametrize(
    "key,value",
    [
        ("schema_version", 2),
        ("target_phi_sign", True),
        ("target_phi_sign", -1),
        ("native_thr_role", "filter"),
        ("dt_ps", 0),
        ("frames", 1),
        ("first_time_ps", -1),
    ],
)
def test_invalid_manifest(manifest: dict, key: str, value: object) -> None:
    manifest[key] = value
    with pytest.raises(ValueError):
        validate_manifest(manifest)


@pytest.mark.parametrize(
    "mutation",
    [
        "protocol",
        "seed",
        "duplicate",
        "hash",
        "cohort",
        "reference",
        "receipt",
        "empty_evidence",
        "missing_evidence",
        "command",
    ],
)
def test_provenance_mismatches(manifest: dict, mutation: str) -> None:
    first = manifest["replicas"][0]
    receipt_path = Path(first["qualification"]["path"])
    receipt = json.loads(receipt_path.read_text())
    if mutation == "protocol":
        manifest["protocol"].pop("restraints")
    elif mutation == "seed":
        first["seed"] = 2
    elif mutation == "duplicate":
        first["name"] = manifest["replicas"][1]["name"]
    elif mutation == "hash":
        first["geometry"]["sha256"] = "bad"
    elif mutation == "cohort":
        manifest["replicas"] = manifest["replicas"][:2]
    elif mutation == "reference":
        manifest["approved_reference"] = artifact(
            Path(manifest["approved_reference"]["path"]), {"target_phi_sign": -1}
        )
    else:
        if mutation == "receipt":
            receipt["mapping_validated"] = False
        elif mutation == "empty_evidence":
            receipt["evidence"]["trajectory"] = []
        elif mutation == "missing_evidence":
            del receipt["evidence"]["trajectory"]
        else:
            receipt["producer_argv"] = []
        first["qualification"] = artifact(receipt_path, receipt)
    with pytest.raises(ValueError):
        validate_manifest(manifest)


@pytest.mark.parametrize("mutation", ["time", "missing", "native", "count"])
def test_frame_rejection(manifest: dict, mutation: str) -> None:
    replica = copy.deepcopy(manifest["replicas"][0])
    path = Path(replica["geometry"]["path"])
    frames = [frame(t) for t in (5000, 10000, 15000, 20000)]
    if mutation == "time":
        frames[1]["time_ps"] = 9000
    elif mutation == "missing":
        frames[0]["rows"].pop()
    elif mutation == "native":
        frames[0]["rows"][0]["native_pass"] = True
    else:
        frames.pop()
    path.write_text("".join(json.dumps(f) + "\n" for f in frames))
    with pytest.raises(ValueError):
        analyze_replica(replica, manifest)
