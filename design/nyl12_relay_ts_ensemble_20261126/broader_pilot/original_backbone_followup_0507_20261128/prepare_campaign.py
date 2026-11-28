"""Freeze the PI-authorized WT/05/07 matched follow-up without launching jobs."""

from __future__ import annotations

import difflib
import hashlib
import json
import logging
from pathlib import Path
import shutil
import sys
from typing import Any

ROOT = Path(__file__).resolve().parents[4]
HERE = Path(__file__).resolve().parent
BASE = HERE.parent
OLD = BASE / "original_backbone_matched_20261127"
PILOT = BASE / "k156_protected_pilot_20261127"
SEEDS = [2026112801, 2026112802]
NAMES = ["WT", "relay_prot101_05", "relay_prot101_07"]
GPUS = [
    "GPU-ec7e1af2-0974-2893-d34b-411eee82bbd6",
    "GPU-40fa5eaf-4a10-3258-d773-7b6c01bdfa9d",
]
sys.path.insert(0, str(ROOT / "src"))
from nyl12_covalent.matched_comparison_plan import comparison_matrix  # noqa: E402
from nyl12_covalent.matched_preparation_overlay import (  # noqa: E402
    write_preparation_overlay,
)
from nyl12_covalent.nyl12_sequence_protection import (  # noqa: E402
    MINIMUM_PROTECTED_PRECURSOR,
)


def sha(path: Path) -> str:
    """Return the exact file SHA256 digest."""
    return hashlib.sha256(path.read_bytes()).hexdigest()


def load(path: Path) -> Any:
    """Read an authoritative JSON input."""
    return json.loads(path.read_text())


def write(name: str, value: Any) -> None:
    """Create a new JSON artifact, refusing overwrite."""
    with (HERE / name).open("x") as handle:
        json.dump(value, handle, indent=2, allow_nan=False)
        handle.write("\n")


def prepare() -> None:
    """Validate selection, freeze code and write launch-ready artifacts."""
    ranked_path = (
        PILOT / "original_backbone_triage_20261127/ranked_original_candidates.json"
    )
    ranked = load(ranked_path)
    rows = {r["candidate_id"]: r for r in ranked["candidates"]}
    previous = load(OLD / "prediction_plan.json")
    wt = next(c for c in previous["candidates"] if c["candidate"] == "WT")
    manifest = load(PILOT / "manifest.json")
    mask = manifest["native"]["mask"]
    mutable = set(mask["alpha"]) | {p + 232 for p in mask["beta"]}
    fixed = set(range(1, 329)) - mutable
    if len(fixed) != 101 or not MINIMUM_PROTECTED_PRECURSOR <= fixed:
        raise ValueError("Audited 101-position fixed union/minimum mismatch")
    receipt = Path(manifest["request"]["protection_receipt"])
    if sha(receipt) != manifest["request"]["protection_sha256"]:
        raise ValueError("Protection receipt changed")
    sequences = {"WT": wt["sequences"]["alpha"] + wt["sequences"]["beta"]}
    sequences.update(
        {n: r["alpha_sequence"] + r["beta_sequence"] for n, r in rows.items()}
    )
    audits = []
    candidates = []
    for index, name in enumerate(NAMES):
        query = sequences[name]
        if len(query) != 328 or any(a not in "ACDEFGHIKLMNPQRSTVWY" for a in query):
            raise ValueError(f"Invalid exact precursor: {name}")
        violations = [p for p in fixed if query[p - 1] != sequences["WT"][p - 1]]
        if violations:
            raise ValueError(f"Protected position violations: {name}: {violations}")
        if name != "WT":
            row = rows[name]
            expected = [query[:232]] * 4 + [query[232:]] * 4
            if row["sequence"].split(":") != expected:
                raise ValueError(f"Four-copy sequence ties violated: {name}")
        item = {
            "candidate": name,
            "sequences": {"alpha": query[:232], "beta": query[232:]},
            "gpu_uuid": GPUS[1] if index == 2 else GPUS[0],
        }
        if name == "WT":
            item.update({k: wt[k] for k in ["precursor_a3m", "source_acceptance"]})
            accepted = load(Path(item["source_acceptance"]))
            query_fasta = Path(accepted["command"][-3])
            if (
                "".join(query_fasta.read_text().splitlines()[1:]) != query
                or accepted["status"] != "accepted"
                or accepted["query_sha256"] != sha(query_fasta)
                or accepted["precursor_a3m_sha256"] != sha(Path(item["precursor_a3m"]))
            ):
                raise ValueError("Exact WT MSA cache identity mismatch")
        candidates.append(item)
        audits.append(
            {
                "candidate": name,
                "precursor_length": len(query),
                "split": [232, 96],
                "fixed_positions_pass": True,
                "four_copy_ties_pass": True,
                "precursor_sha256": hashlib.sha256(query.encode()).hexdigest(),
                "source_row_sha256": None
                if name == "WT"
                else hashlib.sha256(
                    json.dumps(rows[name], sort_keys=True).encode()
                ).hexdigest(),
                "hamming": {
                    ref: sum(a != b for a, b in zip(query, sequences[ref], strict=True))
                    for ref in ["WT", "relay_prot101_03", "relay_prot101_06"]
                },
            }
        )
    matched = {"candidate_names": NAMES, "previous_seeds": previous["seeds"]}
    plan = {
        **previous,
        "candidates": candidates,
        "seeds": SEEDS,
        "matched_comparison": matched,
    }
    comparison_matrix(plan)
    snapshot = HERE / "pipeline_source_snapshot"
    shutil.copytree(
        ROOT / "src",
        snapshot / "src",
        ignore=shutil.ignore_patterns("__pycache__", "*.pyc"),
    )
    (snapshot / "scripts").mkdir()
    for source in (ROOT / "scripts").glob("*.py"):
        shutil.copy2(source, snapshot / "scripts" / source.name)
    canonical = ROOT / "src/nyl12_covalent/matched_original_boltz.py"
    overlay = snapshot / "src/nyl12_covalent/matched_original_boltz.py"
    overlay_hashes = write_preparation_overlay(canonical, overlay)
    (HERE / "preparation_overlay.diff").write_text(
        "".join(
            difflib.unified_diff(
                canonical.read_text().splitlines(keepends=True),
                overlay.read_text().splitlines(keepends=True),
                fromfile=str(canonical),
                tofile=str(overlay),
            )
        )
    )
    write("preparation_overlay_manifest.json", overlay_hashes)
    write("prediction_plan.json", plan)
    search_plan = {**plan, "native": plan["engine"]}
    del search_plan["engine"]
    write("search_plan.json", search_plan)
    pins = {str(p): sha(p) for p in sorted(snapshot.rglob("*.py"))}
    amber = load(OLD / "amber_template.json")
    amber["input_sha256"] = {
        p: h for p, h in amber["input_sha256"].items() if not p.startswith(str(OLD))
    }
    amber["input_sha256"].update(pins)
    write("amber_template.json", amber)
    request = load(OLD / "campaign_request.json")
    request.update(
        status="authorized_prepared_not_launched",
        selection="PI-selected original candidates 05 and 07; matched fresh WT",
        candidates=candidates,
        seeds=SEEDS,
        matched_comparison=matched,
        selection_source=str(ranked_path),
        selection_source_sha256=sha(ranked_path),
    )
    write("campaign_request.json", request)
    write(
        "selection_audit.json",
        {
            "status": "accepted_exact_identity_protection_and_ties",
            "selection_source": str(ranked_path),
            "selection_source_sha256": sha(ranked_path),
            "mask_source": str(PILOT / "manifest.json"),
            "mask_source_sha256": sha(PILOT / "manifest.json"),
            "protection_receipt": str(receipt),
            "protection_receipt_sha256": sha(receipt),
            "fixed_precursor_positions": sorted(fixed),
            "candidates": audits,
            "MSA_policy": "Reuse only exact accepted WT cache; fresh 05/07 query searches; no global scan",
        },
    )
    pins.update(
        {
            str(HERE / n): sha(HERE / n)
            for n in ["prediction_plan.json", "amber_template.json"]
        }
    )
    pins[str(ROOT / "scripts/run_nyl12_job.py")] = sha(
        ROOT / "scripts/run_nyl12_job.py"
    )
    config = {
        "repository_root": str(ROOT),
        "campaign_root": str(HERE),
        "python": previous["engine"]["python"],
        "source_snapshot": str(snapshot),
        "prediction_plan": str(HERE / "prediction_plan.json"),
        "amber_template": str(HERE / "amber_template.json"),
        "source_sha256": pins,
    }
    # The orchestrator needs the project environment (parmed, numpy, pandas).
    config["python"] = load(OLD / "controller_config.json")["python"]
    write("controller_config.json", config)
    launchers = []
    for name in NAMES[1:] + ["controller"]:
        stage = "controller" if name == "controller" else f"msa_{name}"
        argv = [
            config["python"],
            str(ROOT / "scripts/run_nyl12_job.py"),
            "launch",
            "--session",
            f"nyl12_0507_{stage}_20261128",
            "--output-dir",
            str(HERE / "jobs" / stage),
            "--cwd",
            str(ROOT),
            "--env",
            f"PYTHONPATH={snapshot / 'src'}",
            "--env",
            f"NYL12_PROJECT_ROOT={ROOT}",
            "--env",
            "OMP_NUM_THREADS=2",
            "--env",
            "OPENBLAS_NUM_THREADS=1",
            "--env",
            "MKL_NUM_THREADS=2",
            "--input",
            str(HERE / "controller_config.json"),
            "--input",
            str(HERE / "prediction_plan.json"),
            "--",
            config["python"],
        ]
        if name == "controller":
            argv += [
                str(snapshot / "scripts/run_original_matched_comparison.py"),
                "--config",
                str(HERE / "controller_config.json"),
            ]
        else:
            argv += [
                str(snapshot / "scripts/run_matched_original_boltz.py"),
                str(HERE / "search_plan.json"),
                str(HERE / "prediction"),
                "--stage",
                "search",
                "--candidate",
                name,
            ]
        launchers.append({"stage": stage, "argv": argv})
    write(
        "launch_commands.json",
        {"status": "prepared_not_executed", "launch_in_order": launchers},
    )
    write(
        "preparation_hashes.json",
        {str(p): sha(p) for p in sorted(HERE.iterdir()) if p.is_file()},
    )
    logging.info("Prepared six cases without launching: %s", HERE)


if __name__ == "__main__":
    logging.basicConfig(level=logging.INFO, format="%(levelname)s %(message)s")
    prepare()
