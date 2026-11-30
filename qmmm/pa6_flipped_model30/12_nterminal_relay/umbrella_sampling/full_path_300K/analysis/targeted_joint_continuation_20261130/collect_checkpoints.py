"""Fit finite native accepted checkpoints with canonical prefix replacement."""

from __future__ import annotations

import json
from pathlib import Path
import time

import numpy as np

from checkpoint_merge import merge_chunks
from run_native import journal, verify
from nyl12_covalent.neb_umbrella_campaign import digest, write_json
from nyl12_covalent.relay_pooled_estimator import point
from nyl12_covalent.relay_pooled_parity import validate_parity
from nyl12_covalent.relay_umbrella_analysis_io import load_block
from nyl12_covalent.relay_umbrella_cv import RelayBiasWindow

BASE = Path(__file__).resolve().parent


def accepted(job: dict, reference: dict) -> tuple[list, list]:
    """Validate a contiguous accepted production prefix and source identity."""
    cfg = json.loads(Path(job["prepared"]).read_text())
    row = cfg["windows"][0]
    blocks, proofs = [], []
    for spec in row["stages"]:
        if not spec["pmf_included"]:
            continue
        folder = Path(spec["input"]).parent
        receipt = folder / "analysis_acceptance.json"
        if not receipt.exists():
            break
        block = load_block(
            receipt,
            temperature=reference["temperature_K"],
            hamiltonian=reference["physical_hamiltonian_sha256"],
            diagnostic_columns=reference["diagnostic_columns"],
        )
        if block["window"] != job["label"] or len(block["values"]) != 100:
            raise ValueError("Native accepted history/frame mismatch")
        parity = validate_parity(block, RelayBiasWindow(**spec["bias"]))
        blocks.append(block)
        proofs.append(
            dict(
                receipt=str(receipt),
                receipt_sha256=digest(receipt),
                source_sha256=block["source_sha256"],
                parity=parity,
            )
        )
    if blocks:
        times = np.array(
            [float(r["time_ps"]) for b in blocks for r in b["original_rows"]]
        )
        if not np.allclose(np.diff(times), 0.05, atol=1e-4, rtol=0):
            raise ValueError("Discontinuous native production clock")
    return blocks, proofs


def checkpoint(manifest: dict, target: int, output: Path) -> dict:
    """Use all eligible new states and exactly target appended blocks per old one."""
    sources = json.loads((BASE / "baseline/canonical_sources.json").read_text())
    with np.load(BASE / "baseline/pool.npz") as native:
        q, counts = native["q"].copy(), native["counts"].copy()
    updates, proofs = [], []
    for job in manifest["jobs"]:
        blocks, proof = accepted(job, sources["config"])
        new = job["lineage"]["new_history"]
        if new and len(blocks) < 2:
            continue
        if not new and len(blocks) < target:
            raise ValueError("Checkpoint prefix incomplete")
        use = blocks if new else blocks[:target]
        values = np.concatenate([b["values"][:, :3] for b in use])
        if new:
            values = values[100:]
        cfg = json.loads(Path(job["prepared"]).read_text())
        state_id = (
            f"late_joint_20261130/{job['label']}"
            if new
            else job["lineage"]["logical_state_id"]
        )
        updates.append(
            dict(
                state_id=state_id,
                bias=cfg["windows"][0]["bias"],
                new_history=new,
                q=values,
                production_horizon_ps=5 * len(use) + (0 if new else 15),
                source_lineage=job["lineage"],
            )
        )
        proofs.extend(proof[: len(use)])
    data = merge_chunks(q, sources["states"], counts, updates)
    data.update(config=sources["config"], proofs=proofs, bootstrap_eligible=False)
    output.mkdir(parents=True)
    report, _, reduced, logweights = point(data)
    write_json(output / "point.json", report)
    np.savez_compressed(
        output / "pool.npz", q=data["q"], counts=data["counts"], logweights=logweights
    )
    write_json(
        output / "canonical_sources.json",
        dict(
            states=data["states"],
            proofs=[*sources["proofs"], *proofs],
            config=data["config"],
            baseline_sha256={
                n: digest(BASE / "baseline" / n)
                for n in ["canonical_sources.json", "pool.npz"]
            },
        ),
    )
    record = dict(
        process_complete=True,
        states=len(data["states"]),
        frames=len(data["q"]),
        native_bias_matrix_shape=list(reduced.shape),
        all_eligible_three_CV_biases_included=True,
        prefix_replacement=True,
        once_only_discard_ps=5,
        new_histories_included=sum(u["new_history"] for u in updates),
        sampling_converged=False,
        scientific_acceptance=False,
        conditional_CI="Not launched by this bounded release",
    )
    write_json(output / "acceptance.json", record)
    return record


def main() -> None:
    """Observe every300seconds and fit20/25/30ps prefixes without repeated LLM polls."""
    manifest = verify()
    completed = []
    start = time.monotonic()
    journal(
        "intent",
        "Start source-pinned48h checkpoint collector; extend20/25/30ps; eligible newlate10/15ps; fullbiasMBAR; prefix replacement; no duplicateburnin",
    )
    while time.monotonic() - start < 48 * 3600:
        verify()
        levels = []
        failed = []
        for job in manifest["jobs"]:
            cfg = json.loads(Path(job["prepared"]).read_text())
            row = cfg["windows"][0]
            status = Path(job["prepared"]).parent / "window_status.json"
            if status.exists() and json.loads(status.read_text())["status"] == "failed":
                failed.append(job["label"])
            if not job["lineage"]["new_history"]:
                levels.append(
                    sum(
                        (Path(s["input"]).parent / "analysis_acceptance.json").exists()
                        for s in row["stages"]
                        if s["pmf_included"]
                    )
                )
        if failed:
            raise RuntimeError(f"Native release failure: {failed}")
        for target in [1, 2, 3]:
            if target not in completed and min(levels) >= target:
                journal(
                    "intent",
                    f"Fit canonical continuation {15 + 5 * target}ps; sourcebound eligible histories",
                )
                result = checkpoint(
                    manifest,
                    target,
                    BASE / f"checkpoints/continuation_{15 + 5 * target}ps",
                )
                completed.append(target)
                journal(
                    "outcome",
                    f"Canonical checkpoint accepted computationally: {result}",
                )
        write_json(
            BASE / "collector_state.json",
            dict(
                completed=completed,
                minimum_appended_5ps_blocks=min(levels),
                sampling_converged=False,
            ),
        )
        new_complete = all(
            (Path(j["prepared"]).parent / "window_status.json").exists()
            and json.loads(
                (Path(j["prepared"]).parent / "window_status.json").read_text()
            ).get("status")
            == "completed"
            for j in manifest["jobs"]
            if j["lineage"]["new_history"]
        )
        if completed == [1, 2, 3] and new_complete:
            final = BASE / "checkpoints/final_all_eligible"
            if not final.exists():
                journal(
                    "intent",
                    "Fit final full eligible release including all six late3CV histories",
                )
                result = checkpoint(manifest, 3, final)
                if result["new_histories_included"] != 6:
                    raise ValueError("All six new late histories must be included")
                journal("outcome", f"Final accepted sourcepool: {result}")
            return
        time.sleep(300)
    raise TimeoutError("Collector48h wallbudget reached")


if __name__ == "__main__":
    main()
