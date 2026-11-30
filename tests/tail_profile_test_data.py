"""Synthetic alanine-only fixtures; no campaign sequences or coordinates."""

from __future__ import annotations

import json
from pathlib import Path
import sys

from nyl12_covalent.prospective_tail_masks import PROFILES, RETAINED
from nyl12_covalent.tail_profile_gates import PARENTS, digest


def synthetic_baseline(directory: Path) -> dict:
    """Create a local mask, CA-only homopolymers and dummy engine/checkpoint.

    Args:
        directory: Test-owned temporary directory for all synthetic artifacts.

    Returns:
        Complete baseline metadata usable by the pure orchestration tests.
    """
    fixed = set(RETAINED | PROFILES["combined"] | {1})
    for position in range(1, 329):
        if len(fixed) == 101:
            break
        fixed.add(position)
    mutable = set(range(1, 329)) - fixed
    templates = []
    for index, name in enumerate((*PARENTS, "ES")):
        path = directory / f"{name}.pdb"
        lines = []
        serial = 0
        for chain in "ABCDEFGH":
            for position in range(1, (232 if chain in "ABCD" else 96) + 1):
                serial += 1
                lines.append(
                    f"ATOM  {serial:5d}  CA  ALA {chain}{position:4d}    "
                    f"{float(index):8.3f}{0.0:8.3f}{0.0:8.3f}  1.00  0.00           C\n"
                )
        path.write_text("".join(lines))
        templates.append({"id": name, "pdb": str(path)})
    engine = directory / "synthetic_engine"
    engine.mkdir()
    inputs = []
    for name in (
        "run.py",
        "data_utils.py",
        "model_utils.py",
        "score.py",
        "ligandmpnn_v_32_010_25.pt",
    ):
        path = engine / name
        path.write_text(f"synthetic test artifact: {name}\n")
        inputs.append(path)
    manifest_path = directory / "synthetic_baseline.json"
    baseline = {
        "fixture_manifest_path": str(manifest_path),
        "target_phi_sign": 1,
        "RFD3": False,
        "mask": {
            "alpha": sorted(p for p in mutable if p <= 232),
            "beta": sorted(p - 232 for p in mutable if p > 232),
        },
        "templates": templates[:3],
        "ES_template": templates[3],
        "checkpoint": str(engine / "ligandmpnn_v_32_010_25.pt"),
        "generation_engine": str(engine / "run.py"),
        "score_engine": str(engine / "score.py"),
        "python": sys.executable,
        "environment": {"OMP_NUM_THREADS": "1"},
        "parser_audit": {
            "accepted": True,
            "templates": [
                {"name": p["id"], "pdb_sha256": digest(Path(p["pdb"]))}
                for p in templates[:3]
            ],
        },
        "source_sha256": {
            str(p): digest(p) for p in [*inputs, *[Path(t["pdb"]) for t in templates]]
        },
    }
    manifest_path.write_text(json.dumps(baseline))
    return baseline
