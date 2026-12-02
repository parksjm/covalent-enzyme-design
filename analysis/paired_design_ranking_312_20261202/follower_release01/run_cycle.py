"""Rank one immutable inspection snapshot and qualify its publication evidence."""

from __future__ import annotations

import hashlib
import json
import os
import shutil
import sys
from pathlib import Path
from typing import Any

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE / "source"))
import build_report  # noqa: E402


def digest(path: Path) -> str:
    """Hash exact artifact bytes."""
    return hashlib.sha256(path.read_bytes()).hexdigest()


def validate(result: dict[str, Any], universe: dict[str, str]) -> None:
    """Fail closed on identity, protection, native confidence or physics mismatch."""
    rows = result["ranked"] + result["rejections"]
    actual = {r["candidate"]: r["sequence_sha256"] for r in rows}
    if actual != universe or len(rows) != len(universe):
        raise ValueError("Fixed approved sequence universe changed")
    if result["target_phi_sign"] != 1 or len(result["objectives_maximize"]) != 5:
        raise ValueError("Qualified ranking/chemistry contract changed")
    indexed = {(c["candidate"], c["seed"]): c for c in result["cases"]}
    for row in result["ranked"]:
        if (
            not row["protection_status"].startswith("passed")
            or row["complete_seeds"] != 2
        ):
            raise ValueError("Protection or paired evidence gate failed")
        for seed in result["required_seeds"]:
            c = indexed[row["candidate"], seed]
            if c["state"] != "complete" or not all(
                c[k] is True
                for k in (
                    "native_physically_accepted",
                    "force_converged",
                    "chemical_accepted",
                    "assembly_accepted",
                )
            ):
                raise ValueError("Physics/assembly gate failed")
            sites = [s for s in c["sites"] if s["stage"] == "Amber_relaxed"]
            if len(sites) != 4 or {s["site"] for s in sites} != {
                "AE",
                "BF",
                "CG",
                "DH",
            }:
                raise ValueError("Four physical sites required")
            if c["contact5_mean"] is None or c["protein_iptm"] is None:
                raise ValueError("Missing native confidence evidence")


def pin_files(hashes: dict[str, str], cache: Path) -> dict[str, dict[str, str]]:
    """Copy exact consumed inputs into a deduplicated descriptive artifact cache."""
    cache.mkdir(exist_ok=True)
    index_path = cache / "index.json"
    index = json.loads(index_path.read_text()) if index_path.exists() else {}
    pinned = {}
    for name, expected in hashes.items():
        path = Path(name)
        if digest(path) != expected:
            raise ValueError(f"Source changed during cycle: {path}")
        if expected not in index:
            target = cache / f"artifact_{len(index) + 1:05d}_{path.name}"
            shutil.copyfile(path, target)
            if digest(target) != expected:
                raise ValueError("Pinned copy identity mismatch")
            index[expected] = str(target)
        target = Path(index[expected])
        if digest(target) != expected:
            raise ValueError("Pinned cache identity mismatch")
        pinned[name] = {"sha256": expected, "retained_copy": str(target)}
    temporary = index_path.with_suffix(".tmp")
    temporary.write_text(json.dumps(index, indent=2) + "\n")
    os.replace(temporary, index_path)
    return pinned


def run(snapshot: Path, output: Path, cache: Path) -> dict[str, Any]:
    """Build, verify native CIF/PAE identities, pin inputs, and write manifests."""
    closure = json.loads((HERE / "closure.json").read_text())
    for name, expected in closure["source_sha256"].items():
        if digest(Path(name)) != expected:
            raise ValueError("Frozen source closure changed")
    output.mkdir(parents=True, exist_ok=False)
    build_report.OUT = output
    build_report.SNAP = snapshot
    build_report.main()
    path = output / "ranking_authoritative.json"
    result = json.loads(path.read_text())
    validate(result, json.loads((HERE / "fixed_universe.json").read_text()))
    # Validate actual PAE alongside each source-bound native CIF, without rescoring.
    hashes = result["source_sha256"]
    native_gates = []
    from adapter import Inputs

    inputs = Inputs()
    inputs.collect(snapshot)
    for case, item in inputs.selected.items():
        if item["native"] is None:
            continue
        cif = Path(item["native"]["native_cif"])
        groups = [
            r
            for r in item["metrics"].get("native_group_scores", [])
            if r["case"] == case and r["group_kind"] == "contact5"
        ]
        if not groups:
            continue
        pae = list(cif.parent.glob("pae_*.npz"))
        if len(pae) != 1 or {r["native_pae_sha256"] for r in groups} != {
            digest(pae[0])
        }:
            raise ValueError(f"Native PAE identity mismatch: {case}")
        hashes[str(pae[0])] = digest(pae[0])
        native_gates.append(
            {
                "case": case,
                "native_cif_sha256": digest(cif),
                "native_pae_sha256": digest(pae[0]),
            }
        )
    hashes.update(closure["source_sha256"])
    pinned = pin_files(hashes, cache)
    (output / "pinned_inputs.json").write_text(json.dumps(pinned, indent=2) + "\n")
    result["source_sha256"] = hashes
    result["native_identity_gates"] = native_gates
    result["follower_qualification"] = {
        "source_closure_verified": True,
        "fixed_universe_verified": True,
        "physics_protection_verified": True,
        "native_CIF_PAE_verified": True,
        "inputs_retained": True,
    }
    path.write_text(json.dumps(result, indent=2, allow_nan=False) + "\n")
    (output / "command.json").write_text(
        json.dumps(
            {
                "python": sys.executable,
                "argv": [
                    str(HERE / "run_cycle.py"),
                    str(snapshot),
                    str(output),
                    str(cache),
                ],
                "source_closure": str(HERE / "closure.json"),
            },
            indent=2,
        )
        + "\n"
    )
    files = sorted(p.name for p in output.iterdir() if p.is_file())
    (output / "TRANSFER_FILES.txt").write_text("\n".join(files) + "\n")
    files += ["TRANSFER_FILES.txt"]
    (output / "MANIFEST.sha256").write_text(
        "".join(digest(output / name) + "  " + name + "\n" for name in files)
    )
    return result["counts"]


if __name__ == "__main__":
    run(*(Path(p) for p in sys.argv[1:]))
