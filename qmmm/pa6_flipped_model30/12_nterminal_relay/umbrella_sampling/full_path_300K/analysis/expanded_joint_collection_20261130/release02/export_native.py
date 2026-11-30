"""Read-only native source validation and immutable compact accepted-block export."""

from __future__ import annotations

import argparse
import json
from pathlib import Path

from block_cache import export_stage
from runtime import journal, verify
from nyl12_covalent.neb_umbrella_campaign import digest, write_json


def export(binding: dict, reference: dict, output: Path) -> dict:
    """Export available contiguous native prefixes and explicit history failures.

    Args:
        binding: Frozen job descriptors with prepared hashes and logical identities.
        reference: Common physical temperature/Hamiltonian and diagnostics.
        output: New analysis-owned cache root, outside native histories.

    Returns:
        Actual exported prefix inventory and explicit invalid/missing native state.
    """
    output.mkdir(parents=True, exist_ok=True)
    jobs, failures = [], []
    adoptions = {}
    adoption_path = binding.get("adoptions")
    if adoption_path and Path(adoption_path).exists():
        for line in Path(adoption_path).read_text().splitlines():
            record = json.loads(line)
            if record["label"] in adoptions:
                raise ValueError("Duplicate adoption for logical native history")
            adoptions[record["label"]] = record
    for original in binding["jobs"]:
        job = dict(original)
        if job["label"] in adoptions:
            record = adoptions[job["label"]]
            if (
                record["parent_prepared"] != job["prepared"]
                or record["parent_prepared_sha256"] != job["prepared_sha256"]
                or record["logical_state_id"] != job["state_id"]
                or record["prefix_replacement"] is not True
                or record["original_worker_exited"] is not True
                or record["native_first5ps_not_rerun"] is not True
                or record["discard_once_ps"] != 5
            ):
                raise ValueError("Invalid exact-prefix source adoption contract")
            Path(record["prepared"]).relative_to(binding["adoption_root"])
            if digest(Path(record["manifest"])) != record["manifest_sha256"]:
                raise ValueError("Adoption manifest changed")
            job.update(
                prepared=record["prepared"],
                prepared_sha256=record["prepared_sha256"],
                adoption=record,
            )
        path = Path(job["prepared"])
        if not path.exists():
            jobs.append(dict(**job, blocks=[], process_state="prepared_pending"))
            continue
        if digest(path) != job["prepared_sha256"]:
            raise ValueError("Pinned prepared changed:" + str(path))
        cfg = json.loads(path.read_text())
        row = cfg["windows"][0]
        status = path.parent / "window_status.json"
        state = (
            json.loads(status.read_text())
            if status.exists()
            else dict(status="not_started")
        )
        blocks = []
        for index, spec in enumerate(s for s in row["stages"] if s["pmf_included"]):
            stage = Path(spec["input"]).parent
            if not (stage / "analysis_acceptance.json").exists():
                break
            cache = (
                output
                / job["label"]
                / ("adopted" if "adoption" in job else "original")
                / f"production_{index + 1:02d}"
            )
            try:
                proof = export_stage(path, spec, reference, cache)
            except Exception as error:
                failures.append(
                    dict(
                        label=job["label"],
                        stage=str(stage),
                        error=f"{type(error).__name__}: {error}",
                        kind="invalid_accepted_receipt",
                    )
                )
                break
            blocks.append(
                dict(
                    path=str(cache),
                    cache_sha256=digest(cache / "cache.json"),
                    native=proof["native"],
                )
            )
        if state["status"] == "failed":
            failures.append(
                dict(label=job["label"], kind="native_failed", native_status=state)
            )
        jobs.append(
            dict(**job, bias=row["bias"], blocks=blocks, process_state=state["status"])
        )
    engines = []
    for proc in Path("/proc").iterdir():
        if not proc.name.isdigit():
            continue
        try:
            cwd = str((proc / "cwd").resolve())
            command = (proc / "cmdline").read_bytes().replace(bytes([0]), b" ").decode()
        except (OSError, UnicodeDecodeError):
            continue
        if (
            any(cwd.startswith(root + "/") for root in binding["native_roots"])
            and "/bin/sander " in command
        ):
            engines.append(int(proc.name))
    result = dict(
        jobs=jobs, failed=failures, native_engines=engines, sampling_converged=False
    )
    write_json(output / "inventory.json", result)
    return result


def main() -> None:
    """Run one journalled source-bound export cycle on its native source host."""
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--binding", type=Path, required=True)
    parser.add_argument("--output", type=Path, required=True)
    args = parser.parse_args()
    verify()
    binding = json.loads(args.binding.read_text())
    journal(
        "intent",
        "Read native accepted prefixes; binding "
        + str(args.binding)
        + " sha256="
        + digest(args.binding),
    )
    result = export(binding, binding["reference"], args.output)
    journal(
        "outcome",
        "Exported prefix counts "
        + json.dumps({j["label"]: len(j["blocks"]) for j in result["jobs"]})
        + "; explicitfailures="
        + json.dumps(result["failed"]),
    )


if __name__ == "__main__":
    main()
