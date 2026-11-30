"""Retain unrounded Boltz alpha pair ipTM using explicit native asymmetry IDs."""

from __future__ import annotations

import json
from pathlib import Path
from typing import Any


def enrich_alpha(result: dict[str, Any]) -> None:
    """Add native score directions; Boltz indexes scored chain then aligned chain."""
    provenance = result["provenance"]
    receipt = json.loads(Path(provenance["mapping_receipt"]).read_text())
    confidence = json.loads(
        Path(provenance["artifacts"]["confidence"]["path"]).read_text()
    )
    ids = {
        r["label_asym_id"]: str(r["native_asym_id"])
        for r in receipt["native_chain_map"]
    }
    pairs = confidence["pair_chains_iptm"]
    for row in result["alpha_pairs"]:
        left, right = ids[row["chn1"]], ids[row["chn2"]]
        row["native_iptm12_exact"] = pairs[right][left]
        row["native_iptm21_exact"] = pairs[left][right]
        row["native_iptm_max_exact"] = max(pairs[right][left], pairs[left][right])
        row["native_confidence_sha256"] = provenance["artifacts"]["confidence"][
            "sha256"
        ]
