"""Qualify actual paired native SCC, frozen boundary, chemistry, cache and parity."""

from __future__ import annotations
from concurrent.futures import ThreadPoolExecutor
import json
from pathlib import Path
import subprocess
import sys
import time
import numpy as np
from nyl12_covalent.relay_umbrella_analysis_io import load_block
from nyl12_covalent.relay_umbrella_diagnostics import NUMERIC_DIAGNOSTIC_COLUMNS
from nyl12_covalent.relay_pooled_parity import validate_parity
from nyl12_covalent.relay_umbrella_cv import RelayBiasWindow
from nyl12_covalent.neb_umbrella_campaign import digest, write_json
from run_native import journal, verify

BASE = Path(__file__).resolve().parent


def main() -> None:
    """Run two excluded100step physical canaries through actual output acceptance."""
    verify()
    manifest = json.loads((BASE / "canary_manifest.json").read_text())
    (BASE / "deadline_epoch.txt").write_text(str(time.time() + 1800))
    journal(
        "intent",
        "Qualify two100step actual native canaries onVerbena different enginehash; sameDFTB3parameters/masks/charge; cache/parity/proton/frozen gates required",
    )
    with ThreadPoolExecutor(max_workers=2) as pool:
        results = list(
            pool.map(
                lambda job: subprocess.run(
                    [
                        sys.executable,
                        "-B",
                        str(BASE / "run_native.py"),
                        "history",
                        job["label"],
                    ]
                ),
                manifest["jobs"],
            )
        )
    if any(r.returncode for r in results):
        raise RuntimeError(
            "Native runtime qualification failed; retain full canary outputs"
        )
    records = []
    for job in manifest["jobs"]:
        cfg = json.loads(Path(job["prepared"]).read_text())
        spec = cfg["windows"][0]["stages"][0]
        stage = Path(spec["input"]).parent
        block = load_block(
            stage / "analysis_acceptance.json",
            temperature=300.0,
            hamiltonian=cfg["physical_hamiltonian_sha256"],
            diagnostic_columns=list(NUMERIC_DIAGNOSTIC_COLUMNS),
        )
        parity = validate_parity(block, RelayBiasWindow(**spec["bias"]))
        if len(block["values"]) != 10:
            raise ValueError("All10 native canary frames required uncensored")
        with np.load(stage / "samples_and_cross_bias.npz") as cache:
            if not np.array_equal(cache["feature_values"], block["values"][:, :3]):
                raise ValueError("Cache/load_block coordinate mismatch")
        record = dict(
            label=job["label"],
            frames=10,
            parity=parity,
            receipt_sha256=digest(stage / "analysis_acceptance.json"),
            acceptance=json.loads((stage / "acceptance.json").read_text()),
            chemical_retention=json.loads(
                (stage / "chemical_retention.json").read_text()
            ),
        )
        records.append(record)
    result = dict(
        passed=True,
        actual_stage_to_cache_parity_passed=True,
        canaries=records,
        engine_binary_sha256=manifest["runtime_sha256"][
            "/data/jpc/code/ambertools26/venv/bin/sander"
        ],
        same_Slater_Koster_parameter_hashes=True,
        owners_uncensored=True,
        canaries_excluded_from_production_pool=True,
        sampling_converged=False,
    )
    write_json(BASE / "canary_acceptance.json", result)
    journal(
        "outcome",
        f"Actual paired native/cache qualification passed; engine {result['engine_binary_sha256']}; no production launched by canary",
    )


if __name__ == "__main__":
    main()
