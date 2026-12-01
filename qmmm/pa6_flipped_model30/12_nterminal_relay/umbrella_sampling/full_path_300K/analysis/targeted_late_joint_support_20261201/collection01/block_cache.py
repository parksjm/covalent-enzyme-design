"""Source-bound accepted native block export; no raw coordinate transfer."""

from __future__ import annotations

import json
import re
from pathlib import Path
from typing import Any

import numpy as np

from nyl12_covalent.neb_umbrella_campaign import digest, write_json
from nyl12_covalent.relay_pooled_parity import validate_parity
from nyl12_covalent.relay_umbrella_analysis_io import load_block
from nyl12_covalent.relay_umbrella_cv import RelayBiasWindow


def export_stage(
    prepared: Path, spec: dict, reference: dict, output: Path, frame_stride: int = 100
) -> dict:
    """Validate a real native receipt and preserve its uncensored compact values.

    Args:
        prepared: Exact native diagnostic campaign manifest.
        spec: Explicit absolute input path and native bias definition.
        reference: Frozen common physical and diagnostic specification.
        output: New immutable per-stage cache directory.
        frame_stride: Explicit native ntwx cadence; production100, canary10.

    Returns:
        Complete native/source/parity binding and cache hashes.
    """
    stage = Path(spec["input"]).parent
    receipt = stage / "analysis_acceptance.json"
    cfg = json.loads(prepared.read_text())
    sourceproof = json.loads((stage / "sourceproof.json").read_text())
    if sourceproof["prepared_sha256"] != digest(prepared):
        raise ValueError("Accepted receipt bound to a different prepared root")
    block = load_block(
        receipt,
        temperature=reference["temperature_K"],
        hamiltonian=reference["physical_hamiltonian_sha256"],
        diagnostic_columns=reference["diagnostic_columns"],
    )
    if block["window"] not in {row["label"] for row in cfg["windows"]}:
        raise ValueError("Accepted block native lineage differs")
    mdin_stride = re.search(
        r"\bntwx\s*=\s*(\d+)", (stage / "run.mdin").read_text(), re.I
    )
    if mdin_stride is None or int(mdin_stride[1]) != frame_stride:
        raise ValueError("Explicit frame stride differs from native mdin")
    if frame_stride not in (10, 100) or spec["steps"] % frame_stride:
        raise ValueError("Invalid explicit native frame stride")
    if len(block["values"]) != spec["steps"] // frame_stride:
        raise ValueError("Accepted native stage sample count differs")
    for name, expected in sourceproof["native_artifacts_sha256"].items():
        if digest(prepared.parent / name) != expected:
            raise ValueError("Accepted native artifact hash changed:" + name)
    parity = validate_parity(block, RelayBiasWindow(**spec["bias"]))
    times = np.array([float(row["time_ps"]) for row in block["original_rows"]])
    identity = dict(
        prepared=str(prepared),
        prepared_sha256=digest(prepared),
        receipt=str(receipt),
        receipt_sha256=digest(receipt),
        source_sha256=block["source_sha256"],
        bias=spec["bias"],
        window=block["window"],
        frames=len(times),
        frame_stride=frame_stride,
        pmf_included=spec["pmf_included"],
        sampled_duration_ps=block["sampled_duration_ps"],
        parity=parity,
        uncensored=True,
    )
    if output.exists():
        old = json.loads((output / "cache.json").read_text())
        if (
            old["native"] != identity
            or digest(output / "values.npz") != old["values_sha256"]
        ):
            raise ValueError("Accepted cache identity changed")
        return old
    output.mkdir(parents=True)
    np.savez_compressed(output / "values.npz", q=block["values"][:, :3], time_ps=times)
    result = dict(native=identity, values_sha256=digest(output / "values.npz"))
    write_json(output / "cache.json", result)
    return result


def read_cache(folder: Path) -> tuple[np.ndarray, np.ndarray, dict[str, Any]]:
    """Load one immutable exported native cache after verifying its payload hash.

    Args:
        folder: Per-stage exported cache path.

    Returns:
        All physical coordinate rows, native times, and immutable source proof.
    """
    proof = json.loads((folder / "cache.json").read_text())
    if digest(folder / "values.npz") != proof["values_sha256"]:
        raise ValueError("Compact accepted values hash changed")
    with np.load(folder / "values.npz") as payload:
        q, times = payload["q"].copy(), payload["time_ps"].copy()
    if q.shape != (proof["native"]["frames"], 3) or not np.isfinite(q).all():
        raise ValueError("Compact physical sample shape/finite gate failed")
    if len(times) != len(q) or (
        len(times) > 1
        and not np.allclose(
            np.diff(times), proof["native"]["frame_stride"] * 0.0005, rtol=0, atol=1e-4
        )
    ):
        raise ValueError("Native compact clock is not contiguous")
    return q, times, proof
