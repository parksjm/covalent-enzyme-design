"""Explicit acceptance-receipt adapter for incomplete frozen metric joins."""

from __future__ import annotations

import hashlib
import json
from pathlib import Path
from typing import Any

from .sequence_ranking_normalize import truth


def overlay_acceptance(snapshot: dict[str, Any], report: Path) -> dict[str, str]:
    """Fill missing model gates from exact case-matched acceptance receipts.

    Args:
        snapshot: Mutable snapshot copy, never the original input file.
        report: Full metrics report containing Amber receipt paths.

    Returns:
        SHA256 hashes of the report and every consumed receipt.

    Raises:
        ValueError: Case identities, duplicate cases or existing gates conflict.
    """
    hashes = {str(report.resolve()): hashlib.sha256(report.read_bytes()).hexdigest()}
    cases = {r["case"]: r for r in snapshot["tables"]["cases_wide.csv"]}
    seen = set()
    mapping = {
        "native_physically_accepted": "native_accepted",
        "force_converged": "force_converged",
        "chemical_accepted": "chemical_after_accepted",
        "assembly_accepted": "endpoint_assembly_accepted",
    }
    for item in json.loads(report.read_text())["Amber"]:
        name = item["case"]
        if name in seen:
            raise ValueError(f"Duplicate acceptance case {name}")
        seen.add(name)
        if not item.get("receipt"):
            continue
        path = Path(item["receipt"])
        payload = path.read_bytes()
        hashes[str(path.resolve())] = hashlib.sha256(payload).hexdigest()
        receipt = json.loads(payload)
        if receipt["case"] != name or name not in cases:
            raise ValueError("Acceptance receipt case mismatch")
        row = cases[name]
        for target, source in mapping.items():
            value = receipt[source]
            if not isinstance(value, bool):
                raise ValueError(f"Nonboolean acceptance flag {source}")
            if row.get(target) not in (None, "") and truth(row[target]) != value:
                raise ValueError(
                    f"Conflicting existing acceptance gate {name}: {target}"
                )
            row[target] = value
        row["acceptance_receipt"] = str(path)
    return hashes
