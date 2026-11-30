"""Prepare profile-qualified candidate MSAs and independent upstream case plans."""

from __future__ import annotations

import argparse
from contextlib import contextmanager
import fcntl
import hashlib
import json
import os
from pathlib import Path
import sys
import time
from typing import Any, Iterator

UPSTREAM = Path(__file__).resolve().parents[2]
SOURCE = UPSTREAM / "release01"
sys.path.insert(0, str(SOURCE / "vendor"))
from campaign_common import digest, journal, verify, write  # noqa: E402
from deadline_budget import native_msa, require_budget  # noqa: E402
from prepare_native_msas import audit_csv  # noqa: E402


def sequence_hash(value: str) -> str:
    """Return the exact UTF8 sequence identity."""
    return hashlib.sha256(value.encode()).hexdigest()


def validate_candidate(record: dict[str, Any], receipt: dict[str, Any]) -> None:
    """Reject unaccepted profiles, changed queries and broken four-copy ties."""
    name = record["candidate_id"]
    if not name or any(
        c not in "abcdefghijklmnopqrstuvwxyzABCDEFGHIJKLMNOPQRSTUVWXYZ0123456789_-"
        for c in name
    ):
        raise ValueError("Candidate identifier must be a safe descriptive filename")
    expected = ":".join([record["alpha_sequence"]] * 4 + [record["beta_sequence"]] * 4)
    if (
        record["sequence"] != expected
        or len(record["alpha_sequence"]) != 232
        or len(record["beta_sequence"]) != 96
    ):
        raise ValueError("Require exact mature alpha232/beta96 four-copy sequences")
    if receipt["accepted"] is not True or receipt["candidate_id"] != name:
        raise ValueError("Explicit candidate protection acceptance required")
    if receipt["profile_ids"] != record["profile_ids"]:
        raise ValueError("Candidate profile lineage mismatch")
    for field in ("alpha_sequence", "beta_sequence", "sequence"):
        if receipt[f"{field}_sha256"] != sequence_hash(record[field]):
            raise ValueError(f"Protection receipt/query mismatch: {field}")
    verify(receipt["source_sha256"])


@contextmanager
def locked(path: Path) -> Iterator[None]:
    """Serialize updates to one declared preparation artifact."""
    path.parent.mkdir(parents=True, exist_ok=True)
    with path.open("a") as handle:
        fcntl.flock(handle, fcntl.LOCK_EX)
        yield


@contextmanager
def server_slot(cache: Path, deadline: str) -> Iterator[None]:
    """Bound this cohort's native MSA server work to two concurrent submissions."""
    handles = [(cache / f"server_slot_v2_{i}.lock").open("a") for i in range(2)]
    try:
        while require_budget(deadline) > 0:
            for handle in handles:
                try:
                    fcntl.flock(handle, fcntl.LOCK_EX | fcntl.LOCK_NB)
                except BlockingIOError:
                    continue
                yield
                return
            time.sleep(min(5, require_budget(deadline)))
        raise TimeoutError("Two-slot MSA preparation resource wait exhausted")
    finally:
        for handle in handles:
            handle.close()


def cache_entry(record: dict[str, Any], template: dict[str, Any]) -> Path:
    """Reuse exact query/settings/provider identity with descriptive cache paths."""
    cache = UPSTREAM / "msa_cache"
    identity = dict(
        alpha=record["alpha_sequence"],
        beta=record["beta_sequence"],
        settings=template["settings"],
        provider="server",
        expected_module_sha256=template["expected_module_sha256"],
    )
    with locked(cache / "index.lock"):
        index = cache / "index.json"
        entries = json.loads(index.read_text()) if index.exists() else []
        for row in entries:
            if row["identity"] == identity:
                return Path(row["directory"])
        directory = cache / record["candidate_id"]
        if directory.exists():
            raise FileExistsError("Candidate cache name already has another identity")
        directory.mkdir()
        entries.append(dict(identity=identity, directory=str(directory)))
        write(index, entries)
        return directory


def ensure_msa(
    record: dict[str, Any], baseline: dict[str, Any], fetch: bool, deadline: str
) -> dict[str, Any]:
    """Prepare one exact native paired-query cache, preserving incomplete failures."""
    old = json.loads(Path(baseline["legacy_server_request"]).read_text())
    entry = cache_entry(record, old)
    require_budget(deadline)
    with locked(entry / "prepare_v2.lock"):
        ready = entry / "attempt01/ready.json"
        if ready.exists():
            result = json.loads(ready.read_text())
            verify(result["input_sha256"])
            return result
        request_path = entry / "request.json"
        if not request_path.exists():
            query = json.loads(Path(baseline["approved_template"]).read_text())
            for i, key in enumerate(("alpha_sequence", "beta_sequence")):
                query["sequences"][i]["protein"]["sequence"] = record[key]
                query["sequences"][i]["protein"].pop("msa", None)
            query_path = entry / "query.yaml"
            write(query_path, query)
            name = record["candidate_id"]
            request = {
                **old,
                "targets": {
                    name: {
                        f"{name}_0": record["alpha_sequence"],
                        f"{name}_1": record["beta_sequence"],
                    }
                },
                "inputs": {
                    name: {"path": str(query_path), "sha256": digest(query_path)}
                },
                "source_inputs_sha256": {str(query_path): digest(query_path)},
                "output_directory": str(entry / "attempt01"),
                "prediction_inputs_directory": str(entry / "inputs"),
                "seeds": [2026113003, 2026113004],
            }
            write(request_path, request)
        if not fetch:
            return dict(status="pending", request=str(request_path))
        if (entry / "attempt01").exists():
            raise FileExistsError(
                "Incomplete previous MSA attempt requires explicit review; no resend"
            )
        with (
            server_slot(UPSTREAM / "msa_cache", deadline),
            (entry / "preparation.log").open("x") as log,
        ):
            native_msa(
                [
                    baseline["runtime"]["python"],
                    str(SOURCE / "vendor/prepare_native_msas.py"),
                    "--request",
                    str(request_path),
                ],
                env={**os.environ, "CUDA_VISIBLE_DEVICES": "", "OMP_NUM_THREADS": "1"},
                log=log,
                deadline=deadline,
                receipt_path=entry / "native_process_v2.json",
                request_hash=digest(request_path),
            )
        result = json.loads(ready.read_text())
        verify(result["input_sha256"])
        return result


def prepare(
    record_path: Path,
    protection_path: Path,
    seeds: list[int],
    gpu: str,
    fetch: bool,
    authorize: bool,
    deadline: str,
) -> list[Path]:
    """Build fresh case plans only after exact profile and native MSA acceptance."""
    record = json.loads(record_path.read_text())
    protection = json.loads(protection_path.read_text())
    validate_candidate(record, protection)
    baseline = json.loads((UPSTREAM / "preparation_config02.json").read_text())
    verify(baseline["input_sha256"])
    journal(
        baseline,
        "intent",
        f"Prepare upstream {record['candidate_id']}",
        "Profile/query-bound native MSA cache and independent processed features",
    )
    provider = ensure_msa(record, baseline, fetch, deadline)
    if provider["status"] != "ready":
        journal(
            baseline,
            "outcome",
            f"Prepare upstream {record['candidate_id']}",
            f"MSA request prepared: {provider['request']}; no submission",
        )
        return []
    provider_name = next(iter(provider["sequences"]))
    expected = dict(alpha=record["alpha_sequence"], beta=record["beta_sequence"])
    if provider["sequences"][provider_name] != expected:
        raise ValueError("Cache query identity mismatch")
    msa = [row["path"] for row in provider["targets"][provider_name]["msa"]]
    for path, seq in zip(msa, expected.values(), strict=True):
        audit_csv(Path(path), seq)
    plans = []
    for seed in seeds:
        identity = f"{record['candidate_id']}_seed_{seed}"
        input_path = UPSTREAM / "inputs" / f"{identity}.yaml"
        plan_path = UPSTREAM / "plans" / f"{identity}.json"
        if plan_path.exists():
            existing = json.loads(plan_path.read_text())
            verify(existing["input_sha256"])
            if (
                existing["sequences"] != expected
                or existing["case"]["seed"] != seed
                or existing["case"]["gpu_uuid"] != gpu
            ):
                raise ValueError(
                    "Existing case plan differs from exact continuation identity"
                )
            plans.append(plan_path)
            continue
        if input_path.exists():
            raise FileExistsError("Partial prepared input requires explicit review")
        document = json.loads(Path(baseline["approved_template"]).read_text())
        for i, key in enumerate(("alpha_sequence", "beta_sequence")):
            document["sequences"][i]["protein"].update(sequence=record[key], msa=msa[i])
        write(input_path, document)
        case = dict(
            identity=identity,
            candidate=record["candidate_id"],
            seed=seed,
            input=str(input_path),
            output=str(UPSTREAM / "cases" / identity / "runs"),
            work=str(UPSTREAM / "cases" / identity),
            gpu_uuid=gpu,
        )
        pins = {
            **baseline["input_sha256"],
            **provider["input_sha256"],
            str(record_path): digest(record_path),
            str(protection_path): digest(protection_path),
            str(input_path): digest(input_path),
            **protection["source_sha256"],
        }
        plan = {
            **baseline,
            "authorized": authorize,
            "case": case,
            "sequences": expected,
            "msa": msa,
            "input_sha256": pins,
            "protection_receipt": protection,
            "provider_source": provider["request"],
        }
        write(plan_path, plan)
        plans.append(plan_path)
    journal(
        baseline,
        "outcome",
        f"Prepare upstream {record['candidate_id']}",
        f"Prepared {len(plans)} fresh case plans; authorize={authorize}; no predictions launched",
    )
    return plans


def main() -> None:
    """Prepare one candidate; fetching and prediction authorization are explicit flags."""
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--record", type=Path, required=True)
    parser.add_argument("--protection-receipt", type=Path, required=True)
    parser.add_argument("--seed", type=int, action="append", required=True)
    parser.add_argument("--gpu-uuid", required=True)
    parser.add_argument("--fetch-msa", action="store_true")
    parser.add_argument("--authorize", action="store_true")
    parser.add_argument("--deadline", required=True)
    args = parser.parse_args()
    prepare(
        args.record.resolve(),
        args.protection_receipt.resolve(),
        args.seed,
        args.gpu_uuid,
        args.fetch_msa,
        args.authorize,
        args.deadline,
    )


if __name__ == "__main__":
    main()
