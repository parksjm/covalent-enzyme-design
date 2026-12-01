"""Collect actual native targeted prefixes into an exact 204-history pool."""

from __future__ import annotations
import json
from pathlib import Path
import sys
import signal
import time
import numpy as np
from block_cache import export_stage, read_cache
from checkpoint_merge import merge_chunks
from collection_contract import assemble
from combination_gate import combination_gate
from export_native import export
from runtime import BASE, journal, verify
from nyl12_covalent.neb_umbrella_campaign import digest, write_json
from nyl12_covalent.relay_umbrella_cv import RelayBiasWindow, cross_bias_energies
import nyl12_covalent.relay_pooled_sources as pooled_sources

pooled_sources.FIXED = BASE / "fixed_projection"
from nyl12_covalent.relay_pooled_estimator import point, paired_bootstrap  # noqa: E402
from ci_contract import point_parity  # noqa: E402
from recovery_plot import plot_full_path, plot_report  # noqa: E402


def baseline() -> dict:
    """Load the unchanged once-discarded exact192 baseline."""
    sources = json.loads((BASE / "baseline/canonical_sources.json").read_text())
    with np.load(BASE / "baseline/pool.npz") as f:
        return dict(
            q=f["q"].copy(),
            counts=f["counts"].copy(),
            states=sources["states"],
            config=sources["config"],
            proofs=sources["proofs"],
        )


def validate(data: dict, expected: dict) -> None:
    """Require exact prospectively declared204 histories/160800 observations."""
    actual = {
        s["state_id"]: int(n)
        for s, n in zip(data["states"], data["counts"], strict=True)
    }
    if len(actual) != 204 or actual != expected or data["q"].shape != (160800, 3):
        raise ValueError("Final204 identity/count/shape gate failed")
    if len(data["states"]) != 204 or not np.isfinite(data["q"]).all():
        raise ValueError("Duplicate identity or nonfinite coordinates")
    if any(
        s["retained_frames"] != int(n)
        for s, n in zip(data["states"], data["counts"], strict=True)
    ):
        raise ValueError("State count closure differs")


def canary() -> None:
    """Pass actual paired native outputs through exporter, cache and exact merger."""
    cfg = verify()
    gate = combination_gate(cfg)
    if gate["accepted"] is not True:
        raise ValueError("Accepted unchanged physical cross-build proof required")
    native = Path(cfg["native_root"])
    proof = json.loads((native / "canary_acceptance.json").read_text())
    if not proof["passed"]:
        raise ValueError("Paired native canary failed")
    manifest = json.loads((native / "canary_manifest.json").read_text())
    data = baseline()
    updates = []
    receipts = []
    for job in manifest["jobs"]:
        prepared = Path(job["prepared"])
        c = json.loads(prepared.read_text())
        spec = c["windows"][0]["stages"][0]
        out = BASE / "canary_cache" / job["label"]
        receipt = export_stage(prepared, spec, data["config"], out, frame_stride=10)
        q, _, _ = read_cache(out)
        updates.append(
            dict(
                state_id="excluded_canary/" + job["label"],
                q=q,
                bias=spec["bias"],
                new_history=True,
                production_horizon_ps=0,
                source_lineage=job["lineage"],
            )
        )
        receipts.append(receipt)
    merged = merge_chunks(data["q"], data["states"], data["counts"], updates)
    if len(merged["q"]) != 158420 or len(merged["states"]) != 194:
        raise ValueError("Actual canary export/merge count closure failed")
    binding = json.loads((BASE / "binding.json").read_text())
    biases = [RelayBiasWindow(**s["bias"]) for s in data["states"]] + [
        RelayBiasWindow(**s["bias"]) for s in binding["jobs"]
    ]
    matrix = cross_bias_energies(
        dict(zip(("q_acyl", "q_act", "q_del"), merged["q"].T, strict=True)), biases
    )
    if matrix.shape != (204, 158420) or not np.isfinite(matrix).all():
        raise ValueError("Actual204bias matrix finite/shape gate failed")
    write_json(
        BASE / "integration_acceptance.json",
        dict(
            passed=True,
            canaries_excluded=True,
            actual_native_export_cache_merge=True,
            all204_actual_biases=True,
            rows=158420,
            bias_matrix_shape=list(matrix.shape),
            crossbuild=gate,
            canary_receipts=receipts,
            sampling_converged=False,
        ),
    )


def collect() -> None:
    """Fit uncensored new native10/15ps prefixes, with one5ps discard and exactCI queue."""
    cfg = verify()
    gate = combination_gate(cfg)
    if (
        not gate["accepted"]
        or not json.loads((BASE / "integration_acceptance.json").read_text())["passed"]
    ):
        raise ValueError("Integration and cross-build gates required")
    binding = json.loads((BASE / "binding.json").read_text())
    old = baseline()
    completed = set()
    deadline = time.time() + 48 * 3600
    while time.time() < deadline:
        verify()
        inv = export(binding, old["config"], BASE / "native_cache")
        if inv["failed"]:
            write_json(BASE / "native_failures.json", inv["failed"])
        jobs = []
        for j in inv["jobs"]:
            blocks = [read_cache(Path(b["path"])) for b in j["blocks"]]
            jobs.append(
                dict(**{k: v for k, v in j.items() if k != "blocks"}, blocks=blocks)
            )
        prefixes = {j["state_id"]: len(j["blocks"]) for j in jobs}
        write_json(
            BASE / "collector_state.json",
            dict(
                prefixes=prefixes,
                failed=inv["failed"],
                completed_points=sorted(completed),
                scientific_acceptance=False,
                sampling_converged=False,
            ),
        )
        for n in (2, 3):
            if n in completed or min(prefixes.values()) < n:
                continue
            journal(
                "intent",
                f"Fit exact192 baseline plus12 targeted histories common{5 * n}ps native prefixes; allactualk; no repeated discard",
            )
            chosen = [
                dict(
                    **{k: v for k, v in j.items() if k != "blocks"},
                    blocks=j["blocks"][:n],
                )
                for j in jobs
            ]
            data = assemble(old["q"], old["states"], old["counts"], chosen)
            data["config"] = old["config"]
            if n == 3:
                validate(data, cfg["expected_counts"])
            folder = BASE / f"checkpoint_{5 * n:02d}ps"
            folder.mkdir(exist_ok=False)
            report, definitions, _, weights = point(data)
            report.update(
                analysis_scope="targeted204_joint_support",
                supplemental_horizon_ps=str(5 * n),
            )
            if not report["connected"]:
                raise ValueError("Global full204 bias overlap graph disconnected")
            write_json(folder / "point.json", report)
            np.savez_compressed(
                folder / "pool.npz",
                q=data["q"],
                counts=data["counts"],
                logweights=weights,
            )
            write_json(
                folder / "canonical_sources.json",
                dict(
                    states=data["states"],
                    config=old["config"],
                    proofs=[*old["proofs"], *data["proofs"]],
                    combination_gate=gate,
                ),
            )
            plot_full_path(report, definitions, folder)
            plot_report(report, definitions, folder)
            write_json(
                folder / "acceptance.json",
                dict(
                    process_complete=True,
                    states=len(data["states"]),
                    frames=len(data["q"]),
                    prefixes=prefixes,
                    all_actual_biases_included=True,
                    once_only_discard_ps=5,
                    scientific_acceptance=False,
                    sampling_converged=False,
                ),
            )
            completed.add(n)
            journal(
                "outcome",
                f"Accepted computational point{5 * n}ps204histories{len(data['q'])}frames; scientific convergence false",
            )
        if 3 in completed:
            write_json(
                BASE / "ci_ready.json",
                dict(
                    ready=True,
                    exact204_histories=True,
                    frames=160800,
                    point_sha256=digest(BASE / "checkpoint_15ps/point.json"),
                    pool_sha256=digest(BASE / "checkpoint_15ps/pool.npz"),
                    native_drain_required=True,
                    workers=4,
                    replicates=200,
                    chunk_frames=100,
                ),
            )
            return
        time.sleep(300)
    raise TimeoutError("48h native collection budget expired")


def ci() -> None:
    """Wait for exact204 pool and native drain, then run unchanged200 block refits."""
    cfg = verify()
    deadline = time.time() + 48 * 3600
    while time.time() < deadline:
        state = Path(cfg["native_root"]) / "native_state.json"
        if (BASE / "ci_ready.json").exists() and state.exists():
            status = json.loads(state.read_text())
            if status["completed"] == 12 and not status["failed"]:
                break
        time.sleep(300)
    else:
        raise TimeoutError("CI queue48h expired")
    verify()
    signal.alarm(36 * 3600)
    folder = BASE / "checkpoint_15ps"
    sources = json.loads((folder / "canonical_sources.json").read_text())
    with np.load(folder / "pool.npz") as f:
        data = dict(
            q=f["q"].copy(),
            counts=f["counts"].copy(),
            states=sources["states"],
            config=sources["config"],
            bootstrap_eligible=True,
        )
        saved = f["logweights"].copy()
    validate(data, cfg["expected_counts"])
    journal(
        "intent",
        "Recompute exact204 point parity then unchanged200 independent5ps block globalMBAR refits; fourCPUs;36h outer cap",
    )
    report, definitions, reduced, weights = point(data)
    parity = point_parity(
        json.loads((folder / "point.json").read_text()), report, saved, weights
    )
    write_json(BASE / "ci_parity.json", parity)
    result = paired_bootstrap(reduced, data["counts"], definitions, 100, 200, 4)
    write_json(BASE / "conditional_ci.json", result)
    write_json(
        BASE / "ci_acceptance.json",
        dict(
            process_complete=True,
            exact204=True,
            frames=160800,
            parity=parity,
            scientific_acceptance=False,
            sampling_converged=False,
        ),
    )
    journal(
        "outcome",
        "Exact204 conditional200refit completed; disconnected draws explicit; convergence false",
    )


if __name__ == "__main__":
    journal("intent", "Run bounded derived controller mode " + sys.argv[1])
    try:
        {"canary": canary, "collect": collect, "ci": ci}[sys.argv[1]]()
    except Exception as error:
        write_json(
            BASE / (sys.argv[1] + "_failure.json"),
            dict(
                error_type=type(error).__name__,
                error=str(error),
                sampling_converged=False,
            ),
        )
        journal("outcome", f"FAILED {sys.argv[1]} {type(error).__name__}: {error}")
        raise
