"""Create reversible residue-label views while preserving every coordinate."""

from __future__ import annotations

import hashlib
import json
from pathlib import Path
from typing import Any


def export_biological(source: Path, destination: Path) -> dict[str, Any]:
    """Relabel mature-local E–H residues 1–96 as biological 233–328.

    Args:
        source: Qualified canonical mature-local PDB with physical alpha/beta pairs.
        destination: New derived PDB path; source data are never edited.

    Returns:
        Input/output hashes, reversible residue map and coordinate-identity check.
    """
    original = source.read_text().splitlines(keepends=True)
    output, mapping = [], {}
    for line in original:
        if line.startswith(("ATOM  ", "HETATM", "TER   ")) and len(line) >= 26:
            chain = line[21]
            if chain in "ABCDEFGH":
                local = int(line[22:26])
                limit = 232 if chain in "ABCD" else 96
                if not 1 <= local <= limit:
                    raise ValueError(f"Unexpected mature-local residue: {chain}{local}")
                biological = local + (232 if chain in "EFGH" else 0)
                mapping[f"{chain}:{local}"] = f"{chain}:{biological}"
                line = line[:22] + f"{biological:4d}" + line[26:]
        output.append(line)
    if not mapping or len(set(mapping.values())) != len(mapping):
        raise ValueError("Missing or nonbijective biological residue mapping")
    for before, after in zip(original, output, strict=True):
        if before[:22] + before[26:] != after[:22] + after[26:]:
            raise ValueError("Export changed a field other than residue number")
    destination.parent.mkdir(parents=True, exist_ok=True)
    payload = "".join(output)
    if destination.exists() and destination.read_text() != payload:
        raise ValueError("Existing biological view differs; preserve prior artifact")
    if not destination.exists():
        destination.write_text(payload)
    receipt = {
        "source": str(source),
        "destination": str(destination),
        "source_sha256": hashlib.sha256(source.read_bytes()).hexdigest(),
        "destination_sha256": hashlib.sha256(destination.read_bytes()).hexdigest(),
        "mature_local_to_biological": mapping,
        "biological_to_mature_local": {v: k for k, v in mapping.items()},
        "coordinates_and_other_fields_identical": True,
        "beta_catalytic_thr_biological_residue": 233,
        "physical_pairs": ["AE", "BF", "CG", "DH"],
    }
    destination.with_suffix(".mapping.json").write_text(
        json.dumps(receipt, indent=2, sort_keys=True) + "\n"
    )
    return receipt
