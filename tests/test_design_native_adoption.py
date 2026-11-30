"""Qualify native identity adaptation against actual hashed temporary artifacts."""

from __future__ import annotations

import json
from pathlib import Path

import pytest

from nyl12_covalent.design_native_adoption import materialize_native_adapter
from nyl12_covalent.design_pipeline_manifest import digest


@pytest.mark.parametrize(
    "problem", [None, "output", "query", "identity", "qc", "unhashed"]
)
def test_native_adoption_preserves_original_identity_and_outputs(
    tmp_path: Path, problem: str | None
) -> None:
    """No guessed output hash or sequence substitution can cross native acceptance."""
    native, qc, cif, query = [
        tmp_path / name
        for name in ("upstream.json", "assessment.json", "prediction.cif", "query.yaml")
    ]
    cif.write_text("native coordinates")
    query.write_text("exact query")
    original = dict(
        candidate="tail_01",
        actual_seed=1,
        exit_status=0,
        prediction_cif=str(cif),
        output_sha256={str(cif): digest(cif)},
        input_yaml_sha256=digest(query),
    )
    assessment = dict(candidate="tail_01", actual_seed=1, physically_accepted=True)
    if problem == "output":
        cif.write_text("changed")
    elif problem == "query":
        query.write_text("changed")
    elif problem == "identity":
        original["candidate"] = "different"
    elif problem == "qc":
        assessment["physically_accepted"] = False
    elif problem == "unhashed":
        original["output_sha256"] = {}
    native.write_text(json.dumps(original))
    qc.write_text(json.dumps(assessment))
    target = tmp_path / "adapter/native.json"
    config = dict(
        native_adapter=dict(
            native_receipt=str(native),
            input=str(query),
            ligand_graph_manifest="/graph.json",
        ),
        native_qc=str(qc),
        case=dict(
            case="tail_01_seed_1",
            candidate="tail_01",
            seed=1,
            native_receipt=str(target),
        ),
        protocol=dict(approved_reference_manifest="/reference.json"),
        source_sha256={},
    )
    if problem:
        with pytest.raises(ValueError):
            materialize_native_adapter(config)
        assert not target.exists()
    else:
        materialize_native_adapter(config)
        receipt = json.loads(target.read_text())
        assert receipt["prediction_cif_sha256"] == digest(cif)
        assert receipt["target_phi_sign"] == 1
        assert config["source_sha256"][str(native)] == digest(native)
        assert json.loads(native.read_text()) == original
