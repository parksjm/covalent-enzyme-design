"""Wait for extraction then gate selected full restarts on exact native evidence."""

from __future__ import annotations

import csv
import json
import logging
import time
from pathlib import Path

import numpy as np
from parmed.amber import NetCDFRestart

from restart_checks import check_frame
from nyl12_covalent.vmd_export_io import sha

OUT = Path(__file__).resolve().parent / "retry_native_hosts"


def main() -> None:
    """Validate selected restarts without re-reading the full umbrella dataset."""
    deadline = time.monotonic() + 7200
    while True:
        status = json.loads((OUT / "job/status.json").read_text())
        if status["ended_utc"] is not None:
            if status["exit_status"] != 0:
                raise RuntimeError(f"Extraction failed: {status}")
            break
        if time.monotonic() > deadline:
            raise TimeoutError("Extraction exceeded two-hour validation wait")
        time.sleep(30)
    selection = json.loads((OUT / "selection.json").read_text())
    acceptance = json.loads((OUT / "acceptance.json").read_text())
    full = np.load(OUT / "selected_full_coordinates.npz")
    verified = []
    for i, row in enumerate(selection["selected"]):
        dest = OUT / f"{row['stratum']}_{row['role']}_{i + 1:02d}"
        restart = dest / "full_protonated_source.ncrst"
        if sha(restart) != acceptance["templates"][i]["restart_sha256"]:
            raise ValueError("Exported restart hash differs from extraction acceptance")
        handle = NetCDFRestart.open_old(str(restart))
        try:
            xyz = np.asarray(handle.coordinates).reshape(-1, 3).copy()
            box = np.asarray(handle.box).reshape(-1).copy()
        finally:
            handle.close()
        native_rows = list(
            csv.DictReader((Path(row["receipt"]).parent / "raw_features.csv").open())
        )
        native = native_rows[row["source_frame1based"] - 1]
        if int(native["frame"]) != row["source_frame1based"]:
            raise ValueError("Selected native CSV frame index differs")
        q = [float(native[k]) for k in ["q_acyl_A", "q_act_A", "q_del_A"]]
        if q != row["q3cv_A"]:
            raise ValueError("Selected native CSV differs from frozen selected q")
        audit = check_frame(
            xyz,
            box,
            full["coordinates"][i],
            full["boxes"][i],
            q,
            float(full["time_ps"][i]),
            float(native["time_ps"]),
        )
        verified.append(
            dict(
                stratum=row["stratum"],
                role=row["role"],
                source=row["source"],
                source_frame1based=row["source_frame1based"],
                native_receipt_sha256=sha(Path(row["receipt"])),
                restart=str(restart),
                restart_sha256=sha(restart),
                audit=audit,
            )
        )
    report = dict(
        selected_restarts_verified=True,
        all_selected_3CVs_match_native_CSV=True,
        all_five_distances_recomputed_with_native_periodic_box=True,
        no_severe_heavy_contacts=all(
            t["no_severe_heavy_contacts"] for t in acceptance["templates"]
        ),
        status="Selected-coordinate gate passed; chemistry review and sampling limitations remain explicit",
        records=verified,
        source_hashes={
            str(p): sha(p)
            for p in [
                Path(__file__),
                Path(__file__).parent / "restart_checks.py",
                OUT / "selection.json",
                OUT / "acceptance.json",
            ]
        },
    )
    with (OUT / "selected_restart_verification.json").open("x") as handle:
        json.dump(report, handle, indent=2, allow_nan=False)
        handle.write("\n")
    logging.info("Verified %d selected full restarts", len(verified))


if __name__ == "__main__":
    logging.basicConfig(level=logging.INFO)
    main()
