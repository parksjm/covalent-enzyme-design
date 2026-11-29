"""Independently verify the native late-shoulder restart and proton distances."""

from __future__ import annotations

import json
import sys
from pathlib import Path

import numpy as np
from parmed.amber import NetCDFRestart

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE / "source"))
from restart_checks import check_frame  # noqa: E402


def main() -> None:
    """Compare exported restart with exact source coordinates and native CSV."""
    exported = json.loads((HERE / "later_shoulder_export.json").read_text())
    row = exported["selected"]
    source = np.load(HERE / "later_shoulder_native_coordinates.npz")
    restart = NetCDFRestart.open_old(
        str(HERE / "later_shoulder_provisional/full_protonated_source.ncrst")
    )
    try:
        result = check_frame(
            np.asarray(restart.coordinates).reshape(-1, 3),
            np.asarray(restart.box).reshape(-1),
            source["coordinates"][0],
            source["boxes"][0],
            row["q3cv_A"],
            float(source["time_ps"][0]),
            row["native_time_ps"],
        )
    finally:
        restart.close()
    result["raw_tracked_hydrogen_owners"] = json.loads(row["raw"]["hydrogen_owners"])
    result["all_source_coordinates_retained"] = True
    result["tracked_HG1_H1_H2_owner1based"] = [
        int(row["raw"][k]) for k in ["hg1_owner", "nalpha_h1_owner", "nalpha_h2_owner"]
    ]
    assert result["tracked_HG1_H1_H2_owner1based"] == [13905, 13905, 13905]
    assert not json.loads(row["raw"]["ambiguous_hydrogens_within_1_30_A"])
    assert not exported["geometry"]["severe_nonbonded_heavy_contacts"]
    result["coordinate_and_proton_gate_passed"] = True
    result["LigandMPNN_parser_and_full_forward_qualified"] = False
    result["PMF_sampling_converged"] = False
    with (HERE / "independent_restart_verification.json").open("x") as handle:
        json.dump(result, handle, indent=2, allow_nan=False)
        handle.write("\n")


if __name__ == "__main__":
    main()
