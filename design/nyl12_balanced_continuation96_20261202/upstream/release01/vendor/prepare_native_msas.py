"""Run unchanged native provider MSA APIs once, with strict provenance guards."""

from __future__ import annotations

import argparse
import csv
import hashlib
import importlib
import json
import logging
import os
from pathlib import Path
import subprocess
import sys
from typing import Any

LOGGER = logging.getLogger(__name__)
ROOT = Path("/data/jpc/covalent-enzyme-design")


def digest(path: Path) -> str:
    """Return a file's SHA-256 digest."""
    return hashlib.sha256(path.read_bytes()).hexdigest()


def journal(phase: str, action: str) -> None:
    """Append a strict action record before or after grouped provider work."""
    subprocess.run(
        [
            sys.executable,
            str(ROOT / "scripts/record_agent_action.py"),
            "--log",
            str(ROOT / "output_agent_actions/20261021.jsonl"),
            "--agent",
            "msa_arm_design",
            "--phase",
            phase,
            "--action",
            action,
            "--permission-mode",
            "escalated",
            "--reason",
            "Authorized native mature-chain workflow comparison",
            "--rollback",
            "Fresh attempt; retain all outputs and failed evidence; no input deletion",
        ],
        check=True,
    )


def validate_request(request: dict[str, Any]) -> None:
    """Reject altered chemistry, sequence identity, or incomplete source guards."""
    if not request["expected_module_sha256"]:
        raise ValueError("Expected native module hashes must be supplied before launch")
    for name, data in request["targets"].items():
        if list(data) != [f"{name}_0", f"{name}_1"]:
            raise ValueError("Native entity order must remain alpha then beta")
        if [len(s) for s in data.values()] != [232, 96]:
            raise ValueError("Expected mature alpha232 and beta96")
        artifact = request["inputs"][name]
        path = Path(artifact["path"])
        if digest(path) != artifact["sha256"]:
            raise ValueError(f"Changed input: {path}")
        document = json.loads(path.read_text())
        if set(document) != {"version", "sequences"}:
            raise ValueError("Unexpected input templates, restraints or fields")
        alpha, beta, ligand = document["sequences"]
        if [alpha["protein"]["id"], beta["protein"]["id"], ligand["ligand"]["id"]] != [
            list("ABCD"),
            list("EFGH"),
            list("IJKL"),
        ]:
            raise ValueError("Unexpected protein/ligand copies")
        if [alpha["protein"]["sequence"], beta["protein"]["sequence"]] != list(
            data.values()
        ):
            raise ValueError("Native query/prediction sequence mismatch")
        if set(alpha["protein"]) != {"id", "sequence"} or set(beta["protein"]) != {
            "id",
            "sequence",
        }:
            raise ValueError("Input contains non-native MSA or template data")
        if ligand["ligand"] != {
            "id": list("IJKL"),
            "smiles": "[NH3+]CCCCCC(NCCCCCC(NCCCCCC(NCCCCCC([O-])=O)=O)=O)=O",
        }:
            raise ValueError("Unexpected ligand chemistry or coordinates")


def audit_csv(path: Path, query: str) -> dict[str, Any]:
    """Check native CSV query, aligned lengths, depth and explicit pairing keys."""
    rows = list(csv.DictReader(path.open()))
    if not rows or rows[0]["sequence"] != query:
        raise ValueError(f"Wrong native query: {path}")
    if len(rows) < 2:
        raise ValueError(f"Native provider returned query-only MSA: {path}")
    keys: list[int] = []
    for row in rows:
        sequence = row["sequence"]
        if any(c.upper() not in "ACDEFGHIKLMNPQRSTVWYX-" for c in sequence):
            raise ValueError(f"Invalid native alignment alphabet: {path}")
        if sum(not c.islower() for c in sequence) != len(query):
            raise ValueError(f"Invalid native aligned length: {path}")
        keys.append(int(row["key"]))
    paired = [k for k in keys if k >= 0]
    if len(set(paired)) != len(paired):
        raise ValueError(f"Duplicate explicit native pairing key: {path}")
    return {
        "path": str(path),
        "sha256": digest(path),
        "rows": len(rows),
        "paired_rows_including_query_if_native_paired": len(paired),
        "unpaired_rows": keys.count(-1),
        "paired_keys": paired,
    }


def prepare(request_path: Path) -> None:
    """Execute the requested native provider and publish accepted reusable inputs."""
    journal("intent", f"Validate and execute native provider request {request_path}")
    request = json.loads(request_path.read_text())
    validate_request(request)
    package = importlib.import_module("boltz")
    package_root = Path(package.__file__).parent
    for relative, expected in request["expected_module_sha256"].items():
        if digest(package_root / relative) != expected:
            raise ValueError(f"Native provider source changed: {relative}")
    output = Path(request["output_directory"])
    output.mkdir(parents=True, exist_ok=False)
    (output / "request.json").write_text(json.dumps(request, indent=2) + "\n")
    msa = output / "msa"
    msa.mkdir()
    settings = request["settings"]
    timings: list[dict[str, Any]] = []
    database: dict[str, Any] = {}
    if request["provider"] == "server":
        native = importlib.import_module("boltz.main")
        for name, data in request["targets"].items():
            native.compute_msa(
                data=data,
                target_id=name,
                msa_dir=msa,
                msa_server_url=settings["server_url"],
                msa_pairing_strategy=settings["msa_pairing_strategy"],
            )
    elif request["provider"] == "local":
        if not os.environ.get("CUDA_VISIBLE_DEVICES"):
            raise ValueError("Dispatcher must allocate CUDA_VISIBLE_DEVICES")
        native = importlib.import_module("boltz.data.msa.colabfold_local")
        scratch = output / "native_scratch"
        scratch.mkdir()
        for filename in request["db_release"]:
            p = Path(settings["mmseqs_db_dir"]) / filename
            stat = p.stat()
            database[filename] = {
                "path": str(p),
                "bytes": stat.st_size,
                "mtime_ns": stat.st_mtime_ns,
            }
            expected = request["expected_database_identity"][filename]
            if (stat.st_size, stat.st_mtime_ns) != (
                expected["bytes"],
                expected["mtime_ns"],
            ):
                raise ValueError(f"Local database metadata changed: {filename}")
        binary = Path(settings["mmseqs_binary"])
        database["mmseqs_binary_sha256"] = digest(binary)
        if digest(binary) != request["expected_mmseqs_binary_sha256"]:
            raise ValueError("MMseqs executable changed")
        native.compute_msa_colabfold_local_batched(
            targets=request["targets"],
            msa_dir=msa,
            msa_pairing_strategy=settings["msa_pairing_strategy"],
            mmseqs_binary=str(binary),
            mmseqs_db_dir=settings["mmseqs_db_dir"],
            gpu_enabled=True,
            gpu_device=None,
            threads=settings["threads"],
            temp_dir=str(scratch),
            sensitivity=settings["sensitivity"],
            batch_size=settings["batch_size"],
        )
        timings = native.get_timing_log()
    else:
        raise ValueError("Unknown provider")
    (output / "native_timings.json").write_text(json.dumps(timings, indent=2) + "\n")
    accepted: dict[str, Any] = {}
    prediction_inputs = Path(request["prediction_inputs_directory"])
    prediction_inputs.mkdir(parents=True, exist_ok=False)
    for name, data in request["targets"].items():
        audits = [audit_csv(msa / f"{key}.csv", seq) for key, seq in data.items()]
        document = json.loads(Path(request["inputs"][name]["path"]).read_text())
        for entity, row in zip(document["sequences"][:2], audits, strict=True):
            entity["protein"]["msa"] = row["path"]
        path = prediction_inputs / f"{name}.yaml"
        path.write_text(json.dumps(document, indent=2) + "\n")
        accepted[name] = {
            "input": str(path),
            "sha256": digest(path),
            "msa": audits,
            "shared_native_pair_keys": sorted(
                set(audits[0]["paired_keys"]) & set(audits[1]["paired_keys"])
            ),
        }
    receipt = {
        "status": "ready",
        "provider": request["provider"],
        "request": str(request_path),
        "request_sha256": digest(request_path),
        "source_sha256": request["expected_module_sha256"],
        "provider_settings": settings,
        "database_identity": database,
        "targets": accepted,
        "prediction_seeds": request["seeds"],
        "inputs": {name: row["input"] for name, row in accepted.items()},
        "sequences": {
            name: dict(zip(("alpha", "beta"), data.values(), strict=True))
            for name, data in request["targets"].items()
        },
        "input_sha256": {
            str(p): digest(p)
            for p in [
                request_path,
                Path(__file__),
                *(Path(v["path"]) for v in request["inputs"].values()),
                *(Path(v["input"]) for v in accepted.values()),
                *msa.glob("*.csv"),
            ]
        },
        "native_local_scratch_policy": "Native TemporaryDirectory deletes raw A3Ms",
        "scientific_scope": "MSA acceptance only; no model quality claim",
    }
    journal(
        "outcome",
        f"Native provider {request['provider']} completed; publishing ready receipt with CSV hashes",
    )
    pending = output / "ready.pending.json"
    pending.write_text(json.dumps(receipt, indent=2) + "\n")
    pending.rename(output / "ready.json")
    LOGGER.info("Accepted %s provider: %s", request["provider"], output / "ready.json")


def main() -> None:
    """Run one explicitly requested provider preparation job."""
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--request", type=Path, required=True)
    args = parser.parse_args()
    logging.basicConfig(level=logging.INFO)
    prepare(args.request.resolve())


if __name__ == "__main__":
    try:
        main()
    except Exception as exc:
        journal(
            "outcome",
            f"Native provider preparation failed: {type(exc).__name__}: {exc}",
        )
        raise
