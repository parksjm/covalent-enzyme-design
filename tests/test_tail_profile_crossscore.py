"""Check matched crossscore denominators and complete native sequence plumbing."""

import json
from pathlib import Path
import subprocess
import sys
from types import SimpleNamespace

import numpy as np
import pytest

from nyl12_covalent.ligandmpnn_pilot_audit import _pdb_sequences
from nyl12_covalent.prospective_tail_masks import build_profiles
from nyl12_covalent.tail_profile_crossscore import (
    crossscore,
    projection_scores,
    score_flags,
)
from nyl12_covalent.tail_profile_gates import digest, write_new

from tail_profile_test_data import synthetic_baseline


def _stats(sequence: str) -> dict:
    alphabet = list("ACDEFGHIKLMNPQRSTVWYX")
    return {
        "residue_names": dict(
            enumerate(
                f"{c}{p}"
                for c in "ABCDEFGH"
                for p in range(1, (232 if c in "ABCD" else 96) + 1)
            )
        ),
        "alphabet": alphabet,
        "native_sequence": np.array(
            [alphabet.index(a) for a in sequence.replace(":", "")]
        ),
        "log_probs": np.full((2, 1312, 21), -2.0),
        "decoding_order": np.array([np.arange(1312), np.arange(1312)[::-1]]),
        "mask": np.ones(1312),
    }


def test_same_native_logits_explicit_denominators(tmp_path: Path) -> None:
    baseline = synthetic_baseline(tmp_path)
    profiles = build_profiles(baseline)
    native = _pdb_sequences(Path(baseline["templates"][0]["pdb"]))
    sequence = ":".join(native[c] for c in "ABCDEFGH")
    result = projection_scores(_stats(sequence), sequence, profiles)
    assert result["common227"]["AE_design_nll"] == 2.0
    assert result["common237"]["AE_design_nll"] == 2.0
    assert len(result["profile_projections"]) == 4
    flags = score_flags(
        baseline, profiles["combined"], baseline["templates"][0], tmp_path
    )
    assert "--symmetry_weights" not in flags
    assert flags[flags.index("--number_of_batches") + 1] == "2"
    assert flags[flags.index("--ligand_mpnn_use_side_chain_context") + 1] == "1"


def test_bounded_native_crossscore_preserves_union_context(
    tmp_path: Path, monkeypatch: pytest.MonkeyPatch
) -> None:
    baseline = synthetic_baseline(tmp_path)
    manifest = {
        "baseline": baseline,
        "profiles": build_profiles(baseline),
        "source_sha256": {
            str(Path(baseline["fixture_manifest_path"])): digest(
                Path(baseline["fixture_manifest_path"])
            )
        },
    }
    manifest_path = tmp_path / "manifest.json"
    write_new(manifest_path, manifest)
    native = _pdb_sequences(Path(baseline["templates"][0]["pdb"]))
    original = native["A"] + native["E"]
    mutated = original[:234] + ("A" if original[234] != "A" else "V") + original[235:]
    candidate = {
        "candidate_id": "tail_01",
        "sequence": ":".join([mutated[:232]] * 4 + [mutated[232:]] * 4),
        "profile_ids": ["L235_only", "combined"],
    }
    generation = tmp_path / "generation"
    generation.mkdir()
    write_new(
        generation / "scientific_acceptance.json",
        {
            "accepted": True,
            "raw_count": 48,
            "unique_count": 1,
            "manifest_sha256": digest(manifest_path),
        },
    )
    write_new(generation / "deduplicated_pool.json", [candidate])
    wrapper = Path("scripts/score_nyl12_tail_sequence.py").resolve()
    active_sequence = {"value": candidate["sequence"]}
    monkeypatch.setitem(
        sys.modules,
        "torch",
        SimpleNamespace(load=lambda *a, **k: _stats(active_sequence["value"])),
    )
    calls = []

    def fake_run(argv: list[str], **kwargs: object) -> subprocess.CompletedProcess:
        if argv[1] == str(wrapper):
            request = json.loads(Path(argv[2]).read_text())
            assert request["profile"]["profile_id"] == "combined"
            active_sequence["value"] = request["sequence"]
            calls.append(argv)
        return subprocess.CompletedProcess(argv, 0)

    monkeypatch.setattr(
        "nyl12_covalent.tail_profile_crossscore.subprocess.run", fake_run
    )
    output = tmp_path / "scores"
    crossscore(
        manifest_path,
        generation,
        output,
        wrapper,
        "GPU0",
        Path("scripts/record_agent_action.py").resolve(),
    )
    acceptance = json.loads((output / "scientific_acceptance.json").read_text())
    assert acceptance["accepted"]
    assert acceptance["genotypes_including_WT"] == 2
    assert len(calls) == 8
    assert len(json.loads((output / "all_scores.json").read_text())) == 2
    bad_output = tmp_path / "bad_scores"
    gate = generation / "scientific_acceptance.json"
    payload = json.loads(gate.read_text())
    gate.write_text(json.dumps({**payload, "raw_count": 49}))
    with pytest.raises(ValueError, match="Finite generation"):
        crossscore(
            manifest_path,
            generation,
            bad_output,
            wrapper,
            "GPU0",
            Path("scripts/record_agent_action.py").resolve(),
        )
