"""Extract exact canonical146 retained native rows for existing geometry diagnostics."""
from __future__ import annotations

import csv
import hashlib
import json
from pathlib import Path

import numpy as np
from source.reaction_distance_stats import DISTANCES, extract_row


def main() -> None:
    """Verify raw CSV hashes and exact coordinate order before saving diagnostics."""
    here = Path(__file__).resolve().parent
    work = here.parent
    metadata = json.loads((work / "sources.json").read_text())
    expected = np.load(work / "dataset.npz")
    rows, hashes = [], {}
    for state in metadata["states"]:
        history = []
        for proof in metadata["proofs"]:
            if proof["state_id"] != state["state_id"]:
                continue
            paths = [(p, h) for p, h in proof["source_sha256"].items() if p.endswith(".csv")]
            if len(paths) != 1:
                raise ValueError("Expected exactly one native CSV per accepted block")
            filename, expected_hash = paths[0]
            path = Path(filename)
            digest = hashlib.sha256(path.read_bytes()).hexdigest()
            if digest != expected_hash:
                raise ValueError("Native CSV changed after canonical freeze")
            hashes[str(path)] = digest
            with path.open() as handle:
                history.extend(csv.DictReader(handle))
        retained = history[100:]
        if len(retained) != state["retained_frames"]:
            raise ValueError("Once-only discard or native row count mismatch")
        rows.extend(retained)
    q = np.array([[float(r[k]) for k in ("q_acyl_A", "q_act_A", "q_del_A")] for r in rows])
    np.testing.assert_array_equal(q, expected["q"])
    converted = [extract_row(r) for r in rows]
    arrays = {k: np.array([r[k] for r in converted]) for k in (*DISTANCES, "hg1_owner", "nalpha_h1_owner", "nalpha_h2_owner")}
    arrays.update(q=q, time_ps=np.array([float(r["time_ps"]) for r in rows]))
    np.savez_compressed(here / "frames.npz", **arrays)
    (here / "native_source_hashes.json").write_text(json.dumps(hashes, indent=2) + "\n")


if __name__ == "__main__":
    main()
