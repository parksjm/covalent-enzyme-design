"""Compose strict legacy60 export with explicit isolated native extension blocks."""

from __future__ import annotations

import json
from pathlib import Path
import sys
from typing import Any

import numpy as np

from contracts import (
    BASE,
    CAMPAIGN,
    CONTROL,
    digest,
    plan_contract,
    ready,
    verify_bundle,
    verify_release,
    write,
)

sys.path.insert(0, str(BASE / "source/src"))
from nyl12_covalent.direct_fixed_watch_helpers import _relay_request  # noqa: E402
from nyl12_covalent.direct_us_fixed_io import _load_block, load_direct_dataset  # noqa: E402
from nyl12_covalent.direct_us_continuation_io import validate_accepted_stage  # noqa: E402
from nyl12_covalent.relay_umbrella_cv import RelayBiasWindow  # noqa: E402
from nyl12_covalent.relay_umbrella_projection import project_path  # noqa: E402
from nyl12_covalent.fixed_us_statistics import fit_fixed_data  # noqa: E402


def export(horizon: int, output: Path) -> dict[str, Any]:
    """Export only fully native-validated compact observations, retaining source hashes."""
    verify_release()
    plan = plan_contract()
    if not ready(horizon, plan):
        raise ValueError("All63 accepted native prefixes and augmentation required")
    output.mkdir(exist_ok=False)
    augmented = CAMPAIGN / "analysis/fixed_burnin_20261126/augmented"
    config, blocks, sources = load_direct_dataset(
        CAMPAIGN,
        augmented,
        _relay_request(CAMPAIGN),
        continuation_plan=CAMPAIGN / "continuation_60ps_20261126/plan.json",
        horizon_ps=60,
    )
    prepared = json.loads((CAMPAIGN / "prepared.json").read_text())
    biases = [RelayBiasWindow(**row["bias"]) for row in config["windows"]]
    original = {row["label"]: (i, row) for i, row in enumerate(prepared["windows"])}
    for record in plan["stages"]:
        if not 13 <= record["block"] <= horizon // 5:
            continue
        for name, key in [
            ("run.mdin", "mdin_sha256"),
            ("umbrella.RST", "restraint_sha256"),
        ]:
            if digest(Path(record["stage"]) / name) != record[key]:
                raise ValueError("Isolated stage input identity differs")
        sources.update(validate_accepted_stage(record, CONTROL / "augmented"))
        index, row = original[record["window"]]
        blocks.append(
            _load_block(
                CONTROL / "native",
                CONTROL / "augmented",
                row,
                record["label"],
                index,
                prepared,
                biases,
                sources,
            )
        )
    for label in original:
        times = np.asarray(
            [
                float(row["time_ps"])
                for block in sorted(
                    [b for b in blocks if b["window"] == label],
                    key=lambda b: float(b["original_rows"][0]["time_ps"]),
                )
                for row in block["original_rows"]
            ]
        )
        if len(times) != horizon * 20 or not np.allclose(
            np.diff(times), 0.05, atol=1e-4, rtol=0
        ):
            raise ValueError(f"Native continuous all-frame coverage differs: {label}")
    values = np.concatenate([b["values"][:, :3] for b in blocks])
    projection = project_path(values, np.asarray(config["path_3cv_A"]))
    edges = np.asarray(config["relay_base_bin_edges"])
    width = np.diff(edges)[0]
    lower, upper = float(projection["s"].min()), float(projection["s"].max())
    left = min(0, int(np.floor((lower - edges[0]) / width)))
    right = max(len(edges) - 1, int(np.floor((upper - edges[0]) / width)) + 1)
    config["s_bin_edges"] = (edges[0] + np.arange(left, right + 1) * width).tolist()
    config["bin_extension"] = dict(
        rule="Extend outer edges only on the unchanged grid to retain all frames",
        raw_s_range=[lower, upper],
        added_left_bins=-left,
        added_right_bins=right - len(edges) + 1,
        common_bin_width=width,
        frames_censored=0,
    )
    arrays = {}
    records = []
    for i, block in enumerate(blocks):
        item = dict(block)
        for name in ["values", "native_bias_kcal_mol"]:
            key = f"{i}_{name}"
            arrays[key] = item.pop(name)
            item[name] = key
        records.append(item)
    np.savez_compressed(output / "values.npz", **arrays)
    write(
        output / "metadata.json",
        dict(config=config, blocks=records, source_sha256=sources, horizon_ps=horizon),
    )
    proof = dict(
        native_validation_passed=True,
        histories=63,
        horizon_ps=horizon,
        raw_frames=63 * horizon * 20,
        expected_retained_frames=63 * (horizon - 5) * 20,
        frames_censored=0,
        once_only_discard_ps=5,
        native_trajectory_hashes_verified_on_violet=True,
        trajectories_transferred=False,
        native100_plan_sha256=digest(CONTROL / "plan.json"),
        native_parent_plan_sha256=digest(
            CAMPAIGN / "continuation_60ps_20261126/plan.json"
        ),
        dependency_closure_sha256=digest(BASE / "source_pins.json"),
    )
    write(output / "export_acceptance.json", proof)
    parity, _, _ = fit_fixed_data(config, blocks, 5, horizon)
    write(output / "parity_point.json", parity)
    write(
        output / "manifest.json",
        {
            n: digest(output / n)
            for n in [
                "metadata.json",
                "values.npz",
                "export_acceptance.json",
                "parity_point.json",
            ]
        },
    )
    verify_bundle(output)
    return proof


def load(bundle: Path) -> tuple[dict, list, dict]:
    """Load only manifest-verified all-frame native compact payloads."""
    verify_release()
    verify_bundle(bundle)
    data = json.loads((bundle / "metadata.json").read_text())
    with np.load(bundle / "values.npz", allow_pickle=False) as stored:
        for block in data["blocks"]:
            for name in ["values", "native_bias_kcal_mol"]:
                block[name] = stored[block[name]].copy()
    return data["config"], data["blocks"], data["source_sha256"]
