"""Bind96new precursors into two finite qualified upstream waves."""

from __future__ import annotations

from datetime import datetime, timezone
import hashlib
import json
from pathlib import Path
import shutil
from typing import Any

ROOT = Path("/data/jpc/covalent-enzyme-design")
CAMPAIGN = Path(__file__).resolve().parents[1]
PREVIOUS = (
    ROOT
    / "design/nyl12_relay_ts_ensemble_20261126/full_variability_expansion_20261130/core314_comparison/upstream"
)
UP = CAMPAIGN / "upstream"
GPUS = [
    "GPU-ec7e1af2-0974-2893-d34b-411eee82bbd6",
    "GPU-40fa5eaf-4a10-3258-d773-7b6c01bdfa9d",
]


def digest(path: Path) -> str:
    """Hash one immutable manifest-listed file."""
    return hashlib.sha256(path.read_bytes()).hexdigest()


def write(path: Path, payload: Any) -> None:
    """Write one new artifact without replacing previous attempts."""
    path.parent.mkdir(parents=True, exist_ok=True)
    with path.open("x") as handle:
        json.dump(payload, handle, indent=2, allow_nan=False)
        handle.write("\n")


def main() -> None:
    """Copy exact qualified source then emit finite wave manifests and all-case index."""
    plan = json.loads((CAMPAIGN / "pipeline_plan01.json").read_text())
    generation = CAMPAIGN / "generation"
    acceptance = json.loads((generation / "scientific_acceptance.json").read_text())
    if acceptance["accepted"] is not True or acceptance["unique_count"] != 96:
        raise ValueError("Require96acceptedunique candidates")
    pool = json.loads((generation / "deduplicated_pool.json").read_text())
    old = json.loads((PREVIOUS / "cohort_release02.json").read_text())
    # Existing WT cases remain at their exact source paths; matching protocol is adopted.
    wt = [c for c in old["cases"] if c["candidate"] == "WT"]
    if len(wt) != 2:
        raise ValueError("Require2matchedWTcases")
    for case in wt:
        assessment = json.loads(Path(case["assessment"]).read_text())
        native = json.loads(Path(case["native_prediction"]).read_text())
        if assessment["physically_accepted"] is not True or native["exit_status"] != 0:
            raise ValueError("WTnativeacceptancefailed")
        for name, expected in native["output_sha256"].items():
            if digest(Path(name)) != expected:
                raise ValueError("WTnativeoutputchanged")
    shutil.copytree(
        PREVIOUS / "release01",
        UP / "release01",
        ignore=shutil.ignore_patterns("__pycache__"),
    )
    shutil.copytree(
        PREVIOUS / "preparation_source",
        UP / "preparation_source",
        ignore=shutil.ignore_patterns("__pycache__"),
    )
    # Limit actual producer threads and native server slots, not just metadata.
    local_sources = UP / "preparation_source/release02"
    edits = {
        "rolling_upstream.py": [
            (
                "msa = ThreadPoolExecutor(max_workers=2)",
                "msa = ThreadPoolExecutor(max_workers=1)",
            ),
            (
                "producers = [msa.submit(feed.produce) for _ in range(2)]",
                "producers = [msa.submit(feed.produce) for _ in range(1)]",
            ),
        ],
        "prepare_candidate.py": [
            ("for i in range(2)]", "for i in range(1)]"),
        ],
    }
    for filename, replacements in edits.items():
        source = local_sources / filename
        text = source.read_text()
        for original, replacement in replacements:
            if text.count(original) != 1:
                raise ValueError(f"Unexpected qualified source contract: {filename}")
            text = text.replace(original, replacement)
        source.write_text(text)
    cfg = json.loads((PREVIOUS / "preparation_config02.json").read_text())
    pins = dict(cfg["input_sha256"])
    for path in UP.rglob("*.py"):
        pins[str(path)] = digest(path)
    cfg["input_sha256"] = pins
    write(UP / "preparation_config02.json", cfg)
    candidates, cases = [], []
    for i, record in enumerate(pool):
        name = record["candidate_id"]
        record_path = UP / "candidate_records" / f"{name}.json"
        write(record_path, record)
        protection = generation / "candidate_receipts" / f"{name}.json"
        candidates.append(
            {
                "candidate": name,
                "record": str(record_path),
                "protection": str(protection),
                "gpu_uuid": GPUS[i % 2],
                "profile_ids": record["profile_ids"],
                "source_parent": record["source_parents"][0],
                "strata": record["strata"],
            }
        )
        for seed in (2026113003, 2026113004):
            identity = f"{name}_seed_{seed}"
            work = UP / "cases" / identity
            cases.append(
                {
                    "identity": identity,
                    "candidate": name,
                    "seed": seed,
                    "plan": str(UP / "plans" / f"{identity}.json"),
                    "work": str(work),
                    "native_prediction": str(work / "native_prediction.json"),
                    "assessment": str(work / "assessment.json"),
                    "dispatch_process": str(work / "dispatch.process.json"),
                }
            )
    pins.update(
        {
            str(CAMPAIGN / "pipeline_plan01.json"): digest(
                CAMPAIGN / "pipeline_plan01.json"
            ),
            str(generation / "deduplicated_pool.json"): digest(
                generation / "deduplicated_pool.json"
            ),
            str(UP / "preparation_config02.json"): digest(
                UP / "preparation_config02.json"
            ),
        }
    )
    release = {
        **old,
        "authorized": True,
        "source_sha256": pins,
        "candidates": candidates,
        "cases": wt + cases,
        "seeds": [2026113003, 2026113004],
        "max_models": 194,
        "distinct_precursors": 97,
        "distinct_mature_queries_max": 194,
        "gpu_uuids": GPUS,
        "msa_concurrency": 1,
        "gpu0_release": str(UP / "gpu0_release.json"),
        "prediction_cutoff": plan["deadline"],
        "overall_cutoff": plan["deadline"],
        "run": str(UP / "controller_all"),
        "runner": str(UP / "release01/upstream_case.py"),
        "source_pool": str(generation / "deduplicated_pool.json"),
        "accepted_generation": str(generation / "scientific_acceptance.json"),
        "parent_release": str(PREVIOUS / "cohort_release02.json"),
        "canary": "continued_001_seed_2026113003",
        "expansion_gate": str(CAMPAIGN / "downstream/canary_acceptance.json"),
        "created_utc": datetime.now(timezone.utc).isoformat(),
        "MD_launched": False,
    }
    write(
        UP / "gpu0_release.json",
        {
            "accepted": True,
            "gpu_uuid": GPUS[0],
            "reason": "Generationcomplete; repeatactualnativeguard",
        },
    )
    write(UP / "cohort_all.json", release)
    for wave in range(2):
        selected = candidates[wave * 48 : (wave + 1) * 48]
        names = {r["candidate"] for r in selected}
        write(
            UP / f"wave{wave + 1:02d}.json",
            {
                **release,
                "candidates": selected,
                "cases": wt + [c for c in cases if c["candidate"] in names],
                "max_models": 98,
                "run": str(UP / f"controller_wave{wave + 1:02d}"),
            },
        )


if __name__ == "__main__":
    main()
