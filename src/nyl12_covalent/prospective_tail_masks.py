"""Prospective exploratory masks; legacy production guards remain authoritative."""

from __future__ import annotations

import argparse
import hashlib
import json
import logging
from pathlib import Path
from typing import Any

from nyl12_covalent.design_sequence_recovery import mapped_positions

PROFILES = {
    "control101": frozenset(),
    "tail_only": frozenset(range(221, 230)),
    "L235_only": frozenset({235}),
    "combined": frozenset({*range(221, 230), 235}),
}
RETAINED = frozenset({113, 156, 186, *range(230, 235), *range(272, 277)})
UNIVERSE = frozenset(range(1, 329))


def build_profiles(manifest: dict[str, Any]) -> dict[str, dict[str, Any]]:
    """Build bounded profiles from the audited 101-fixed mask.

    Args:
        manifest: Existing generation manifest containing alpha/beta mutable mask.

    Returns:
        Named prospective profile records with masks and explicit four-copy ties.

    Raises:
        ValueError: Baseline counts or required protections are inconsistent.
    """
    baseline = mapped_positions(manifest["mask"])
    fixed = UNIVERSE - baseline
    if len(fixed) != 101 or not (RETAINED | PROFILES["combined"]) <= fixed:
        raise ValueError("Require audited 101-fixed baseline and retained protections")
    profiles = {}
    for profile_id, released in PROFILES.items():
        mutable = baseline | released
        mask = {
            "alpha": sorted(p for p in mutable if p <= 232),
            "beta": sorted(p - 232 for p in mutable if p > 232),
        }
        groups = [
            [f"{chain}{p}" for chain in chains]
            for family, chains in [("alpha", "ABCD"), ("beta", "EFGH")]
            for p in mask[family]
        ]
        profiles[profile_id] = {
            "profile_id": profile_id,
            "status": "exploratory_requires_profile_aware_generation_qualification",
            "production_ready": False,
            "generation_launched": False,
            "legacy_validation_updated": False,
            "numbering": "alpha 1-232 A-D; beta local 1-96 E-H = precursor 233-328",
            "scope": "same-length sequence variation; no autocleavage calculation",
            "released_precursor_positions": sorted(released),
            "retained_required_precursor_positions": sorted(RETAINED),
            "protected_precursor_positions": sorted(UNIVERSE - mutable),
            "mask": mask,
            "counts": {
                "fixed": 328 - len(mutable),
                "mutable": len(mutable),
                "mutable_alpha": len(mask["alpha"]),
                "mutable_beta": len(mask["beta"]),
                "mutable_across_four_copies": 4 * len(mutable),
            },
            "redesigned_residues": " ".join(p for group in groups for p in group),
            "tied_positions": groups,
            "qualification_gate": [
                "Explicit profile-aware sequence validation; legacy guards unchanged",
                "Native generation mask/tie feature qualification before launch",
                "Preserve current 24-design cohort and all publication receipts",
            ],
        }
    return profiles


def write_profiles(manifest_path: Path, review_path: Path, output: Path) -> None:
    """Write new prospective artifacts without overwriting existing files.

    Args:
        manifest_path: Audited baseline generation manifest.
        review_path: Literature review supporting only exploratory release.
        output: New artifact directory, which must not already exist.

    Raises:
        FileExistsError: Output directory already exists.
        ValueError: Baseline mask does not meet the required checks.
    """
    profiles = build_profiles(json.loads(manifest_path.read_text()))
    sources = [
        manifest_path,
        review_path,
        Path(__file__),
        Path(__file__).with_name("design_sequence_recovery.py"),
    ]
    hashes = {
        str(p.resolve()): hashlib.sha256(p.read_bytes()).hexdigest() for p in sources
    }
    output.mkdir(parents=True, exist_ok=False)
    for profile_id, profile in profiles.items():
        profile["source_sha256"] = hashes
        (output / f"{profile_id}.json").write_text(json.dumps(profile, indent=2) + "\n")
    (output / "manifest.json").write_text(
        json.dumps(
            {
                "schema_version": 1,
                "status": "exploratory_preparation_only",
                "legacy_validation_updated": False,
                "generation_launched": False,
                "source_sha256": hashes,
                "profiles": {
                    name: record["counts"] for name, record in profiles.items()
                },
            },
            indent=2,
        )
        + "\n"
    )
    logging.info("Prepared %d exploratory profiles in %s", len(profiles), output)


def main(argv: list[str] | None = None) -> None:
    """Parse explicit baseline/review/output paths and prepare profiles.

    Args:
        argv: Optional command-line argument list.
    """
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--manifest", required=True, type=Path)
    parser.add_argument("--review", required=True, type=Path)
    parser.add_argument("--output", required=True, type=Path)
    args = parser.parse_args(argv)
    logging.basicConfig(level=logging.INFO)
    write_profiles(args.manifest, args.review, args.output)


if __name__ == "__main__":
    main()
