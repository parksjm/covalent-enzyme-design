"""Bind completed upstream native evidence to the existing Amber case contract."""

from __future__ import annotations

import json
from pathlib import Path
from typing import Any

from .design_pipeline_manifest import digest, read_json, verify_hashes


def materialize_native_adapter(config: dict[str, Any]) -> None:
    """Create the explicit coordinate/chemistry adapter after successful native QC.

    Args:
        config: Source-pinned Amber template with ``native_adapter`` specifying
            the upstream receipt, query input and ligand graph manifest.

    Raises:
        ValueError: Native identity, output hashes or physical acceptance differ.
    """
    adapter = config["native_adapter"]
    source = Path(adapter["native_receipt"])
    native = read_json(source)
    qc = read_json(config["native_qc"])
    case = config["case"]
    if (
        native["exit_status"] != 0
        or qc["physically_accepted"] is not True
        or native["candidate"] != case["candidate"]
        or native["actual_seed"] != case["seed"]
        or qc["candidate"] != case["candidate"]
        or qc["actual_seed"] != case["seed"]
    ):
        raise ValueError("Completed upstream native identity/physical QC required")
    verify_hashes(native["output_sha256"])
    coordinates = native["prediction_cif"]
    if coordinates not in native["output_sha256"]:
        raise ValueError("Upstream native coordinate hash missing")
    query = Path(adapter["input"])
    if digest(query) != native["input_yaml_sha256"]:
        raise ValueError("Upstream query identity changed")
    record = {
        "case": case["case"],
        "candidate": case["candidate"],
        "seed": case["seed"],
        "status": "native_prediction_completed",
        "exit_status": 0,
        "target_phi_sign": 1,
        "prediction_cif": coordinates,
        "prediction_cif_sha256": native["output_sha256"][coordinates],
        "approved_reference_manifest": config["protocol"][
            "approved_reference_manifest"
        ],
        "ligand_graph_manifest": adapter["ligand_graph_manifest"],
        "input_sha256": {str(query): digest(query), str(source): digest(source)},
    }
    target = Path(case["native_receipt"])
    target.parent.mkdir(parents=True, exist_ok=True)
    with target.open("x") as stream:
        json.dump(record, stream, indent=2, allow_nan=False)
        stream.write("\n")
    config["source_sha256"].update(
        {
            str(source): digest(source),
            str(query): digest(query),
            **native["output_sha256"],
        }
    )
