"""Actual native1ps and existing5ps source→cache→exactmerge→MBAR→render canary."""

from __future__ import annotations

from copy import deepcopy
import json
from pathlib import Path
import numpy as np

from block_cache import export_stage, read_cache
from collection_contract import assemble
from fit_checkpoint import fit
from runtime import BASE, journal
from nyl12_covalent.neb_umbrella_campaign import write_json


def main() -> None:
    """Qualify actual native artifacts, exact recovered baseline and rendered output."""
    baseline = BASE / "baseline"
    sources = json.loads((baseline / "canonical_sources.json").read_text())
    reference = sources["config"]
    campaign = BASE.parents[1]
    repaired = campaign / "targeted_joint_repair_20261130/release01"
    manifest = json.loads((repaired / "manifest.json").read_text())
    first = manifest["jobs"][0]
    prepared = Path(first["prepared"])
    cfg = json.loads(prepared.read_text())
    spec = cfg["windows"][0]["stages"][0]
    journal(
        "intent",
        "Actual repairednative1ps→sourcecache canary; no native artifact writes",
    )
    one = export_stage(prepared, spec, reference, BASE / "canary/native1ps")
    five_prepared = campaign.parent / "prepared.json"
    full = json.loads(five_prepared.read_text())
    row = next(r for r in full["windows"] if r["label"] == "activation_full_001")
    folder = campaign.parent / "activation_full_001/22_production_5ps"
    spec = dict(
        input=str(folder / "run.mdin"), steps=10000, bias=row["bias"], pmf_included=True
    )
    five = export_stage(five_prepared, spec, reference, BASE / "canary/existing5ps")
    qlast, times, proof = read_cache(BASE / "canary/existing5ps")
    with np.load(baseline / "pool.npz") as old:
        q, counts = old["q"].copy(), old["counts"].copy()
    stop = int(counts[0])
    np.testing.assert_allclose(q[stop - 100 : stop], qlast, rtol=0, atol=0)
    truncated = np.concatenate([q[: stop - 100], q[stop:]])
    states = deepcopy(sources["states"])
    states[0]["retained_frames"] -= 100
    shorter = counts.copy()
    shorter[0] -= 100
    jobs = [
        dict(
            state_id=states[0]["state_id"],
            bias=states[0]["bias"],
            new_history=False,
            blocks=[(qlast, times, proof)],
            lineage=dict(canary_exact_prefix_reconstruction=True),
        )
    ]
    data = assemble(truncated, states, shorter, jobs)
    np.testing.assert_array_equal(data["q"], q)
    np.testing.assert_array_equal(data["counts"], counts)
    data.update(
        config=reference,
        baseline_proofs=sources["proofs"],
        combination_gate=dict(accepted=False, status="Azalea_only_source_canary"),
    )
    journal(
        "outcome",
        "Actualnative1ps andexisting5ps cache passed; exactbaseline reconstruction no duplicateframe",
    )
    journal(
        "intent",
        "Actual existing5ps→exact174baseline merge→originalfullMBAR→qualified fullpath/diagnostic renderer",
    )
    result = fit(
        data,
        BASE / "canary/point_render",
        "source_canary",
    )
    write_json(
        BASE / "canary/acceptance.json",
        dict(
            passed=True,
            actual_native1ps_frames=one["native"]["frames"],
            actual_existing5ps_frames=five["native"]["frames"],
            exact_baseline_reconstruction=True,
            estimator_and_render_complete=True,
            states=result["states"],
            frames=result["frames"],
            native_source_sha256=[
                one["native"]["source_sha256"],
                five["native"]["source_sha256"],
            ],
            no_new_scientific_samples=True,
            sampling_converged=False,
        ),
    )
    journal(
        "outcome",
        "Actual native→cache→exactmerge→point→render canary passed:"
        + json.dumps(result),
    )


if __name__ == "__main__":
    main()
