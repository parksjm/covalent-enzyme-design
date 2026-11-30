"""Verify unrounded directional native ipTM uses the audited matrix orientation."""

import json
from pathlib import Path

from alpha_precision import enrich_alpha


def test_scored_then_aligned_native_matrix(tmp_path: Path) -> None:
    """Use explicit nonconsecutive native IDs and asymmetry to catch transposition."""
    receipt = tmp_path / "receipt.json"
    receipt.write_text(
        json.dumps(
            {
                "native_chain_map": [
                    {"label_asym_id": "X", "native_asym_id": 5},
                    {"label_asym_id": "Y", "native_asym_id": 2},
                ]
            }
        )
    )
    confidence = tmp_path / "confidence.json"
    confidence.write_text(
        json.dumps(
            {"pair_chains_iptm": {"5": {"2": 0.123456789}, "2": {"5": 0.987654321}}}
        )
    )
    result = {
        "provenance": {
            "mapping_receipt": str(receipt),
            "artifacts": {
                "confidence": {"path": str(confidence), "sha256": "bound-test-digest"}
            },
        },
        "alpha_pairs": [{"chn1": "X", "chn2": "Y"}],
    }
    enrich_alpha(result)
    row = result["alpha_pairs"][0]
    assert row["native_iptm12_exact"] == 0.987654321
    assert row["native_iptm21_exact"] == 0.123456789
    assert row["native_iptm_max_exact"] == 0.987654321
    assert row["native_confidence_sha256"] == "bound-test-digest"
