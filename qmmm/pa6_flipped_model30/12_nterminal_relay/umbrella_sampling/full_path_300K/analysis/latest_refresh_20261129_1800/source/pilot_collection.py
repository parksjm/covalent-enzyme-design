"""Validate and collect feature-named native two/three-CV pilot observations."""

from __future__ import annotations

import json
from pathlib import Path

import numpy as np

from nyl12_covalent.relay_pooled_parity import validate_parity
from nyl12_covalent.relay_umbrella_analysis_io import digest, load_block
from nyl12_covalent.relay_umbrella_cv import RelayBiasWindow


def read(path: Path) -> dict:
    """Read one explicit JSON record; malformed records fail immediately."""
    return json.loads(path.read_text())


def plans(registry: dict, reference: dict) -> list[tuple[dict, dict, Path]]:
    """Verify frozen plan identities and return all declared workers without drops."""
    workers = []
    for cohort in registry["cohorts"]:
        path = Path(cohort["prepared"])
        if digest(path) != cohort["sha256"]:
            raise ValueError("Frozen pilot prepared identity changed")
        cfg = read(path)
        if (
            cfg["physical_hamiltonian_sha256"]
            != reference["physical_hamiltonian_sha256"]
            or cfg["temperature_K"] != reference["temperature_K"]
            or len(cfg["windows"]) != cohort["workers"]
            or sorted(r["label"] for r in cfg["windows"]) != sorted(cohort["labels"])
        ):
            raise ValueError("Pilot physical method/temperature/worker count differs")
        for row in cfg["windows"]:
            declared = cohort.get("feature_names", ["q_acyl", "q_del"])
            if row["bias"]["feature_names"] != declared:
                raise ValueError("Pilot bias differs from explicit registry CV order")
            RelayBiasWindow(**row["bias"])
            workers.append((cfg, row, path.parent))
    ids = [str(base / row["label"]) for _, row, base in workers]
    if len(workers) != registry["expected_workers"] or len(set(ids)) != len(ids):
        raise ValueError("Expected unique fixed worker inventory")
    return workers


def accepted_stage(base: Path, row: dict, spec: dict, reference: dict) -> dict:
    """Apply existing native hash, process, SCC, coordinate and CV parity contracts."""
    if spec["pmf_included"] != (spec["kind"] == "production"):
        raise ValueError("Equilibration/production sampling role mismatch")
    folder = base / row["label"] / spec["label"]
    block = load_block(
        folder / "analysis_acceptance.json",
        temperature=reference["temperature_K"],
        hamiltonian=reference["physical_hamiltonian_sha256"],
        diagnostic_columns=reference["diagnostic_columns"],
    )
    if block["window"] != row["label"]:
        raise ValueError("Accepted stage belongs to another worker")
    block["parity"] = validate_parity(block, RelayBiasWindow(**spec["bias"]))
    expected_ps = spec["steps"] * 0.0005
    if block["sampled_duration_ps"] != expected_ps or len(block["values"]) != round(
        expected_ps * 20
    ):
        raise ValueError("Unexpected native timestep/frame duration")
    return block


def geometry_summary(block: dict, expected_owners: list[int]) -> dict:
    """Describe accepted biased geometry and proton populations without censoring."""
    q = block["values"][:, :3]
    rows = block["original_rows"]
    owner_names = ("hg1_owner", "nalpha_h1_owner", "nalpha_h2_owner")
    owners = np.array([[int(row[k]) for k in owner_names] for row in rows])
    summaries = {}
    for k in (
        "r_c_n",
        "r_c_og1",
        "r_og1_hg1",
        "r_nleave_hg1",
        "r_nalpha_h1",
        "r_nalpha_h2",
    ):
        x = np.array([float(row[k]) for row in rows])
        summaries[k] = dict(
            min=float(x.min()), mean=float(x.mean()), max=float(x.max())
        )
    nterm_hg = np.array([float(row["r_og1_hg1"]) for row in rows]) - q[:, 1]
    summaries["r_nalpha_hg1"] = dict(
        min=float(nterm_hg.min()),
        mean=float(nterm_hg.mean()),
        max=float(nterm_hg.max()),
    )
    return dict(
        frames=len(q),
        median_q_A=np.median(q, axis=0).tolist(),
        min_q_A=q.min(axis=0).tolist(),
        max_q_A=q.max(axis=0).tolist(),
        contacts_A=summaries,
        expected_owners=expected_owners,
        observed_owner_counts={
            k: {str(v): int((owners[:, j] == v).sum()) for v in np.unique(owners[:, j])}
            for j, k in enumerate(owner_names)
        },
        frames_matching_expected_inventory=int(
            np.all(owners == expected_owners, axis=1).sum()
        ),
        pmf_included=False,
        sampling_converged=False,
        parity=block["parity"],
        source_sha256=block["source_sha256"],
        missing_observables=["water geometry", "attack angles"],
    )


def inventories(workers: list, reference: dict) -> tuple[list, list, dict]:
    """Report available geometry stages, production horizons and terminal failures."""
    geometry, failed, progress = [], [], {}
    for _, row, base in workers:
        folder = base / row["label"]
        state_id = f"{base.name}/{row['label']}"
        status_path = folder / "window_status.json"
        status = None
        if status_path.exists():
            status = read(status_path)
            if status["status"] in ("failed", "diagnostic_completed"):
                failed.append(dict(state_id=state_id, window_status=status))
        job = folder / "job/status.json"
        if job.exists():
            process = read(job)
            if process.get("exit_status") not in (None, 0):
                failed.append(dict(state_id=state_id, job_status=process))
        horizon = 0
        production_gap = False
        for spec in row["stages"]:
            stage = folder / spec["label"]
            outcome = stage / "analysis_outcome.json"
            if outcome.exists() and read(outcome)["status"] == "failed":
                failed.append(
                    dict(state_id=state_id, stage=spec["label"], outcome=read(outcome))
                )
            receipt = stage / "analysis_acceptance.json"
            if spec["kind"] == "production":
                if receipt.exists() and production_gap:
                    raise ValueError("Noncontiguous accepted production prefix")
                if receipt.exists():
                    horizon += 5
                else:
                    production_gap = True
            elif receipt.exists():
                block = accepted_stage(base, row, spec, reference)
                geometry.append(
                    dict(
                        state_id=state_id,
                        stage=spec["label"],
                        **geometry_summary(
                            block, row["validation"]["expected_tracked_hydrogen_owners"]
                        ),
                    )
                )
        progress[state_id] = horizon
        if status is not None and status["status"] == "completed" and horizon != 15:
            failed.append(
                dict(
                    state_id=state_id,
                    error="Worker completed but accepted15ps production prefix is missing",
                )
            )
    return geometry, failed, progress


def collect(workers: list, reference: dict, horizon: int) -> dict:
    """Collect every worker at one fixed prefix, discarding first production5ps once."""
    if horizon not in (10, 15):
        raise ValueError("Only prospective10ps/15ps prefixes authorized")
    selected, counts, states, proofs = [], [], [], []
    seen = set()
    for _, row, base in workers:
        stages = [s for s in row["stages"] if s["kind"] == "production"][: horizon // 5]
        if len(stages) != horizon // 5:
            raise ValueError("Missing declared production stages")
        blocks = []
        for spec in stages:
            if spec["bias"] != row["bias"]:
                raise ValueError("Production bias must remain constant")
            block = accepted_stage(base, row, spec, reference)
            identity = tuple(sorted(block["source_sha256"].items()))
            if identity in seen:
                raise ValueError("Duplicate native source block")
            seen.add(identity)
            blocks.append(block)
            proofs.append(
                dict(
                    state_id=f"{base.name}/{row['label']}",
                    receipt=str(
                        base / row["label"] / spec["label"] / "analysis_acceptance.json"
                    ),
                    receipt_sha256=block["receipt_sha256"],
                    source_sha256=block["source_sha256"],
                    parity=block["parity"],
                )
            )
        times = np.array(
            [float(r["time_ps"]) for b in blocks for r in b["original_rows"]]
        )
        if not np.allclose(np.diff(times), 0.05, atol=1e-4, rtol=0):
            raise ValueError("Discontinuous production chronology")
        q = np.concatenate([b["values"][:, :3] for b in blocks])[100:]
        if q.shape != ((horizon - 5) * 20, 3):
            raise ValueError("Once-only discard/count mismatch")
        selected.append(q)
        counts.append(len(q))
        states.append(
            dict(
                state_id=f"{base.name}/{row['label']}",
                bias=row["bias"],
                production_horizon_ps=horizon,
                retained_frames=len(q),
                discard_once_ps=5,
                source_lineage=row["source_lineage"],
            )
        )
    return dict(
        q=np.concatenate(selected),
        counts=np.array(counts),
        states=states,
        proofs=proofs,
    )
