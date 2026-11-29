"""Strict, read-only native protein geometry QC; independent of pose tiers."""

from __future__ import annotations

import argparse
import hashlib
import json
import math
from collections import Counter
from pathlib import Path
from typing import Any

import numpy as np

from nyl12_covalent.af3_postprocess import AtomSite, read_atom_sites

PROTEIN = set(
    "ALA ARG ASN ASP CYS GLN GLU GLY HIS ILE LEU LYS MET PHE PRO SER THR TRP TYR VAL".split()
)
ALIASES = {
    "HIE": "HIS",
    "HID": "HIS",
    "HIP": "HIS",
    "CYX": "CYS",
    "CYM": "CYS",
    "ASH": "ASP",
    "GLH": "GLU",
    "LYN": "LYS",
}


def _protein_name(name: str) -> str:
    return ALIASES.get(name, name)


REFERENCES = {
    "crystal_n12c_sha256": "e318fddc7142be1efabd6ebbd80ad6d45bf98f6d83f1ea7c1e60add9646d7b8c",
    "WT01_native_sha256": "8a5e5dad7b601fe054bc1f3012e6078420337076b54184be633e3049648f46cf",
    "alpha_sign": 1,
    "threonine_beta_sign": 1,
    "isoleucine_beta_sign": 1,
    "ile_crystal_count": 80,
    "ile_WT01_count": 80,
    "ile_crystal_volume_range": [2.012003569999985, 2.7327480480000017],
    "ile_WT01_volume_range": [2.5969543068401637, 2.7135603515104085],
}
MAX_VIOLATIONS = 30


def _sha256(path: Path) -> str:
    return hashlib.sha256(path.read_bytes()).hexdigest()


def _volume(atoms: dict[str, AtomSite], names: tuple[str, ...]) -> float:
    center, first, second, third = [np.asarray(atoms[n].xyz) for n in names]
    return float(np.dot(first - center, np.cross(second - center, third - center)))


def _read_sites(path: Path) -> list[AtomSite]:
    if path.suffix.lower() != ".pdb":
        return read_atom_sites(path)
    from nyl12_covalent.control_inspection import pdb_atoms

    rows = [
        line
        for line in path.read_text().splitlines()
        if line.startswith(("ATOM  ", "HETATM"))
    ]
    if any(line[16] not in (" ", "A") or line[26] != " " for line in rows):
        raise ValueError("PDB alternate locations/insertion codes unsupported")
    names = {
        (line[21], int(line[22:26]), line[12:16].strip()): line[17:20].strip()
        for line in rows
    }
    return [
        AtomSite(i, element, name, names[(chain, seq, name)], chain, seq, xyz, 0.0)
        for i, ((chain, seq, name), (element, xyz)) in enumerate(
            pdb_atoms(path).items(), 1
        )
    ]


def audit(raw_cif: Path, output: Path) -> dict[str, Any]:
    """Audit native protein covalent geometry and write a bounded JSON report.

    Args:
        raw_cif: Native mmCIF or canonical mature-local PDB; uses project parsers.
        output: New JSON destination. Existing files are never overwritten.

    Returns:
        Acceptance, complete violation counts, bounded examples and input hashes.
        Malformed coordinates and incomplete protein residues are rejected.
    """
    if output.exists():
        raise FileExistsError(output)
    counts: Counter[str] = Counter()
    checked: Counter[str] = Counter()
    violations: list[dict[str, Any]] = []

    def reject(category: str, **details: Any) -> None:
        counts[category] += 1
        if len(violations) < MAX_VIOLATIONS:
            violations.append(dict(category=category, **details))

    result: dict[str, Any] = {
        "input": str(raw_cif.resolve()),
        "input_sha256": _sha256(raw_cif),
        "validator_sha256": _sha256(Path(__file__)),
        "parser_sha256": _sha256(
            Path(__import__("nyl12_covalent.af3_postprocess", fromlist=[""]).__file__)
        ),
        "references": REFERENCES,
        "bounds": {
            "bond_angstrom": [0.8, 2.0],
            "minimum_positive_volume_angstrom3": 0.2,
        },
        "scope": "Physical protein QC; not catalytic pose Tier or inventory acceptance",
    }
    try:
        sites = _read_sites(raw_cif)
    except (ValueError, IndexError) as exc:
        reject("parse_error", message=str(exc))
        sites = []
    residues: dict[tuple[str, int], dict[str, AtomSite]] = {}
    for site in sites:
        if _protein_name(site.residue) not in PROTEIN:
            continue
        if not all(math.isfinite(v) for v in site.xyz):
            reject(
                "nonfinite_coordinate",
                chain=site.chain,
                residue=site.sequence,
                atom=site.name,
            )
        residues.setdefault((site.chain, site.sequence), {})[site.name] = site
    if not residues:
        reject("no_protein")
    for (chain, seq), atoms in sorted(residues.items()):
        source_name = next(iter(atoms.values())).residue
        name = _protein_name(source_name)
        identity = dict(
            chain=chain, residue=seq, resname=source_name, classified_resname=name
        )
        required = {"N", "CA", "C", "O"}
        if name != "GLY":
            required.add("CB")
        if name == "THR":
            required.update(["OG1", "CG2"])
        if name == "ILE":
            required.update(["CG1", "CG2"])
        missing = sorted(required - atoms.keys())
        if missing:
            reject("missing_atoms", **identity, atoms=missing)
        pairs = [
            (atoms.get(a), atoms.get(b), f"{a}-{b}")
            for a, b in [("N", "CA"), ("CA", "C"), ("C", "O")]
        ]
        following = residues.get((chain, seq + 1))
        if following is not None:
            pairs.append((atoms.get("C"), following.get("N"), "C-nextN"))
        for first, second, label in pairs:
            if first is None or second is None:
                continue
            checked["backbone_bonds"] += 1
            distance = math.dist(first.xyz, second.xyz)
            if not math.isfinite(distance) or not 0.8 <= distance <= 2.0:
                reject(
                    "backbone_bond",
                    **identity,
                    bond=label,
                    distance=distance if math.isfinite(distance) else None,
                )
        centers = []
        if name != "GLY":
            centers.append(("alpha", ("CA", "N", "C", "CB")))
        if name == "THR":
            centers.append(("threonine_beta", ("CB", "CA", "OG1", "CG2")))
        if name == "ILE":
            centers.append(("isoleucine_beta", ("CB", "CA", "CG1", "CG2")))
        for label, names in centers:
            if not set(names) <= atoms.keys():
                continue
            checked[label] += 1
            volume = _volume(atoms, names)
            if not math.isfinite(volume) or volume <= 0.2:
                state = (
                    "nonfinite"
                    if not math.isfinite(volume)
                    else ("degenerate" if abs(volume) <= 0.2 else "inverted")
                )
                reject(
                    f"{label}_{state}",
                    **identity,
                    volume=volume if math.isfinite(volume) else None,
                )
    result.update(
        accepted=not bool(counts),
        protein_residues=len(residues),
        checked=dict(checked),
        violation_counts=dict(counts),
        violation_count=sum(counts.values()),
        violations=violations,
        violations_truncated=sum(counts.values()) > len(violations),
    )
    output.parent.mkdir(parents=True, exist_ok=True)
    with output.open("x") as handle:
        json.dump(result, handle, indent=2, allow_nan=False)
        handle.write("\n")
    return result


def main() -> None:
    """Write native QC JSON and exit two for a rejected structure."""
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--input", type=Path, required=True)
    parser.add_argument("--output", type=Path, required=True)
    args = parser.parse_args()
    raise SystemExit(0 if audit(args.input, args.output)["accepted"] else 2)


if __name__ == "__main__":
    main()
