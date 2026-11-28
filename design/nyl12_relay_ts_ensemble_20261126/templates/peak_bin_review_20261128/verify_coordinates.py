"""Independently verify selected native coordinates after the extraction job."""

from __future__ import annotations

import json
import logging
import time
from pathlib import Path

import numpy as np

from nyl12_covalent.relay_umbrella_cv import RAW_FEATURE_NAMES, raw_features
from nyl12_covalent.relay_umbrella_projection import project_path
from nyl12_covalent.vmd_export_io import sha

OUT = Path(__file__).resolve().parent


def main() -> None:
    """Wait for process completion and verify exact ordered native CV values."""
    deadline = time.monotonic() + 7200
    while True:
        status = json.loads((OUT / "job/status.json").read_text())
        if status["ended_utc"] is not None:
            if status["exit_status"] != 0:
                raise RuntimeError(f"Extraction failed: {status}")
            break
        if time.monotonic() > deadline:
            raise TimeoutError("Extraction did not finish within bounded two hours")
        time.sleep(30)
    selection = json.loads((OUT / "selection.json").read_text())
    acceptance = json.loads((OUT / "acceptance.json").read_text())
    sources = json.loads((OUT / "inputs/sources.json").read_text())
    frames = np.load(OUT / "selected_full_coordinates.npz")
    records = []
    for i, row in enumerate(selection["selected"]):
        values = raw_features(frames["coordinates"][i], frames["boxes"][i])
        q = np.array([values[k] for k in RAW_FEATURE_NAMES])
        error = float(np.max(np.abs(q - row["q3cv_A"])))
        # Native CSV calculations use the exact stored NC values as float64.
        if not np.allclose(q, row["q3cv_A"], atol=1e-6, rtol=0):
            raise ValueError(f"Selected full-frame/native CSV 3CV mismatch: {q}, {row}")
        s = float(
            project_path(q[None], np.array(sources["config"]["path_3cv_A"]))["s"][0]
        )
        if abs(s - row["s"]) > 1e-6:
            raise ValueError("Selected full-frame projected progress mismatch")
        if row["stratum"] == "maximum_bin" and not 0.675 <= s < 0.700:
            raise ValueError(
                "Mandatory observed peak frame lies outside registered bin"
            )
        records.append(
            dict(
                stratum=row["stratum"],
                role=row["role"],
                q3cv_A=q.tolist(),
                maximum_CV_error_A=error,
                projected_s=s,
                source=row["source"],
                source_frame1based=row["source_frame1based"],
            )
        )
    report = dict(
        direct_selected_full_coordinate_3CV_verified=True,
        feature_order=list(RAW_FEATURE_NAMES),
        tolerance_A=1e-6,
        all_finite=bool(np.isfinite(frames["coordinates"]).all()),
        no_severe_heavy_contacts=all(
            t["no_severe_heavy_contacts"] for t in acceptance["templates"]
        ),
        inventory_and_proton_owners="See extraction acceptance.json; no chemical identity censorship",
        records=records,
        hashes={
            str(p.relative_to(OUT)): sha(p)
            for p in [
                OUT / "selection.json",
                OUT / "acceptance.json",
                OUT / "selected_full_coordinates.npz",
                Path(__file__),
            ]
        },
    )
    with (OUT / "coordinate_verification.json").open("x") as handle:
        json.dump(report, handle, indent=2, allow_nan=False)
        handle.write("\n")
    logging.info(
        "Verified direct native full-coordinate CVs for %d selected frames",
        len(records),
    )


if __name__ == "__main__":
    logging.basicConfig(level=logging.INFO)
    main()
