#!/usr/bin/env python3
"""Score an explicitly profiled complete sequence with frozen native context."""

from __future__ import annotations

import argparse
import json
from pathlib import Path
import runpy
import sys

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "src"))

from nyl12_covalent.ligandmpnn_pilot_audit import _pdb_sequences  # noqa: E402
from nyl12_covalent.tail_profile_gates import audit_sequence, verify_hashes  # noqa: E402


def main() -> None:
    """Require exact profile/source lineage before injecting the candidate sequence."""
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("request", type=Path)
    args = parser.parse_args()
    request = json.loads(args.request.read_text())
    verify_hashes(request["source_sha256"])
    baseline, profile = request["baseline"], request["profile"]
    engine = Path(baseline["score_engine"])
    if request["pdb"] not in [
        p["pdb"] for p in [*baseline["templates"], baseline["ES_template"]]
    ]:
        raise ValueError("Score input lacks canonical three-parent/ES mapping")
    native = _pdb_sequences(Path(request["pdb"]))
    candidate = audit_sequence(request["sequence"], native, profile, baseline)
    chains = dict(zip("ABCDEFGH", candidate["sequence"].split(":"), strict=True))
    sys.path.insert(0, str(engine.parent))
    import data_utils
    import torch

    if not torch.cuda.is_available():
        raise RuntimeError("Native score requires authorized CUDA; no CPU fallback")
    torch.set_num_threads(2)
    original_parse = data_utils.parse_PDB

    def parse_candidate(*args: object, **kwargs: object) -> tuple:
        result = original_parse(*args, **kwargs)
        protein = result[0]
        for i, (chain, position) in enumerate(
            zip(protein["chain_letters"], protein["R_idx"].tolist(), strict=True)
        ):
            protein["S"][i] = data_utils.alphabet.index(chains[chain][position - 1])
        return result

    data_utils.parse_PDB = parse_candidate
    previous = sys.argv
    try:
        sys.argv = [str(engine), *request["argv"]]
        runpy.run_path(str(engine), run_name="__main__")
    finally:
        data_utils.parse_PDB = original_parse
        sys.argv = previous


if __name__ == "__main__":
    main()
