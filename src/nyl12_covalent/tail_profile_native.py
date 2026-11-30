"""Qualify actual native LigandMPNN sample features without sampling sequences."""

from __future__ import annotations

import copy
from pathlib import Path
import runpy
import sys
from typing import Any

from .tail_profile_gates import (
    ProfileValidator,
    digest,
    native_flags,
    validate_baseline,
    validate_profile,
    verify_hashes,
    write_new,
)


class _Qualified(Exception):
    """Stop native generation after the accepted trained score forward."""


def qualify(
    request: dict[str, Any],
    output: Path,
    *,
    profile_validator: ProfileValidator = validate_profile,
) -> None:
    """Intercept the unchanged native sample boundary and execute trained scoring.

    Args:
        request: Frozen baseline, explicit profile, parent and source hashes.
        output: New directory for exact command and scientific acceptance.
        profile_validator: Strict explicit profile policy; legacy behavior by default.

    Raises:
        ValueError: Native features, masks, ties or trained outputs fail a gate.
        RuntimeError: Authorized CUDA is unavailable or native sampling bypasses gate.
    """
    verify_hashes(request["source_sha256"])
    baseline, profile, template = (
        request["baseline"],
        request["profile"],
        request["template"],
    )
    validate_baseline(baseline)
    profile_validator(profile, baseline)
    if template not in baseline["templates"]:
        raise ValueError("Qualification parent not in canonical native mapping")
    output.mkdir(parents=True, exist_ok=False)
    engine = Path(baseline["generation_engine"])
    sys.path.insert(0, str(engine.parent))
    import torch
    import data_utils
    from model_utils import ProteinMPNN

    if not torch.cuda.is_available():
        raise RuntimeError(
            "Native qualification requires released CUDA; no CPU fallback"
        )
    torch.set_num_threads(2)
    original_sample = ProteinMPNN.sample
    original_parse = data_utils.parse_PDB
    names = [
        f"{c}{p}"
        for c in "ABCDEFGH"
        for p in range(1, (232 if c in "ABCD" else 96) + 1)
    ]
    mutable = set(profile["redesigned_residues"].split())
    indices = {name: i for i, name in enumerate(names)}
    expected_ties = [[indices[n] for n in group] for group in profile["tied_positions"]]

    def parse_exact(*args: object, **kwargs: object) -> tuple:
        result = original_parse(*args, **kwargs)
        protein = result[0]
        actual = [
            f"{c}{p}"
            for c, p in zip(
                protein["chain_letters"], protein["R_idx"].tolist(), strict=True
            )
        ]
        if actual != names or len(protein["Y"]) != 33:
            raise ValueError(
                "Actual native parser changed canonical A-H/33-heavy-ligand mapping"
            )
        return result

    def intercept(model: Any, features: dict[str, Any]) -> None:
        expected = torch.tensor(
            [[int(n in mutable) for n in names]], device=features["chain_mask"].device
        )
        if not torch.equal(features["chain_mask"], expected) or not bool(
            features["mask"].all()
        ):
            raise ValueError(
                "Actual native chain mask/backbone differs from exact profile"
            )
        if features["symmetry_residues"] != expected_ties or features[
            "symmetry_weights"
        ] != [[1.0, 0.0, 0.0, 0.0]] * len(expected_ties):
            raise ValueError("Actual native four-copy ties or A/E weights changed")
        actual_positions = features["R_idx_original"][0].tolist()
        if actual_positions != [int(n[1:]) for n in names]:
            raise ValueError(
                "Native parsed residue order differs from canonical local map"
            )
        if not model.features.use_side_chains:
            raise ValueError("Native model fixed-sidechain context disabled")
        if not bool(features["Y_m"].any()):
            raise ValueError("Native model ligand context missing")
        with torch.no_grad():
            f0 = model.features(features)
            changed = copy.deepcopy(features)
            changed["xyz_37"][0, expected[0].bool(), 5:, :] += 100
            f1 = model.features(changed)
            if not all(torch.equal(a, b) for a, b in zip(f0, f1, strict=True)):
                raise ValueError("Mutable sidechains affect native features")
            changed = copy.deepcopy(features)
            changed["xyz_37"][0, indices["E1"], 9, 0] += 1
            f2 = model.features(changed)
            if not any(not torch.equal(a, b) for a, b in zip(f0, f2, strict=True)):
                raise ValueError("Fixed catalytic Thr OG1 is invisible")
            scored = model.score(features, use_sequence=True)
            if not torch.equal(scored["S"], features["S"]) or not all(
                bool(torch.isfinite(scored[k]).all()) for k in ("logits", "log_probs")
            ):
                raise ValueError("Trained score nonfinite or native sequence changed")
            payload = output / "native_sequence_forward.pt"
            torch.save(scored, payload)
        write_new(
            output / "scientific_acceptance.json",
            {
                "accepted": True,
                "profile_id": profile["profile_id"],
                "parent": template["id"],
                "mutable_rows": int(expected.sum()),
                "fixed_rows": 1312 - int(expected.sum()),
                "ties": len(expected_ties),
                "released_rows_mutable": True,
                "all_other_rows_match_profile": True,
                "actual_native_sample_boundary_intercepted": True,
                "mutable_sidechains_invisible": True,
                "fixed_Thr_OG1_visible": True,
                "full_trained_forward": True,
                "sampled_sequences": 0,
                "source_sha256": request["source_sha256"],
                "output_sha256": digest(payload),
            },
        )
        raise _Qualified

    data_utils.parse_PDB = parse_exact
    ProteinMPNN.sample = intercept
    argv = [
        str(engine),
        *native_flags(
            baseline,
            profile,
            template,
            output / "native",
            profile_validator=profile_validator,
        ),
        "--temperature",
        "0.1",
        "--seed",
        "2026112901",
        "--number_of_batches",
        "1",
        "--save_stats",
        "0",
        "--pack_side_chains",
        "0",
    ]
    write_new(output / "command.json", [sys.executable, *argv])
    previous = sys.argv
    try:
        sys.argv = argv
        try:
            runpy.run_path(str(engine), run_name="__main__")
        except _Qualified:
            return
        raise RuntimeError("Native generation bypassed qualification interception")
    finally:
        data_utils.parse_PDB = original_parse
        ProteinMPNN.sample = original_sample
        sys.argv = previous
