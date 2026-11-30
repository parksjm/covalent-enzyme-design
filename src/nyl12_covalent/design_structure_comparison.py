"""Strict canonical protein maps and proper-rotation structural comparisons."""

from __future__ import annotations

from dataclasses import dataclass
from itertools import permutations, product
from pathlib import Path

import numpy as np
from numpy.typing import NDArray

Key = tuple[str, int, str]
Array = NDArray[np.float64]
BACKBONE = ("N", "CA", "C", "O")
CORE = {
    113: ("PHE", "N CA C O CB CG CD1 CD2 CE1 CE2 CZ".split()),
    156: ("LYS", "N CA C O CB CG CD CE NZ".split()),
    186: ("ASN", "N CA C O CB CG OD1 ND2".split()),
    233: ("THR", "N CA C O CB OG1 CG2".split()),
    272: ("ASP", "N CA C O CB CG OD1 OD2".split()),
    274: ("ASP", "N CA C O CB CG OD1 OD2".split()),
}


@dataclass
class Protein:
    """Canonical biological protein atom coordinates and residue identities."""

    atoms: dict[Key, Array]
    residues: dict[tuple[str, int], str]


def read_protein(path: Path, *, mature_local: bool) -> Protein:
    """Read protein heavy atoms using an explicit beta numbering convention.

    Args:
        path: Fixed-column PDB with chains A-D alpha and E-H beta.
        mature_local: True for beta1-96, False for biological beta233-328.

    Returns:
        Protein map with canonical biological residue indices.

    Raises:
        ValueError: Duplicate, alternate, inserted or nonfinite protein atoms.
    """
    atoms, residues = {}, {}
    for line in path.read_text().splitlines():
        if not line.startswith(("ATOM  ", "HETATM")) or line[21] not in "ABCDEFGH":
            continue
        if line[76:78].strip() in ("H", "D"):
            continue
        if line[16] != " " or line[26] != " ":
            raise ValueError(f"Alternate/insertion identity in {path}: {line[:27]}")
        chain, number = line[21], int(line[22:26])
        if mature_local and chain in "EFGH":
            number += 232
        key = chain, number, line[12:16].strip()
        xyz = np.array([float(line[i : i + 8]) for i in (30, 38, 46)])
        if key in atoms or not np.isfinite(xyz).all():
            raise ValueError(f"Duplicate/nonfinite atom in {path}: {key}")
        atoms[key] = xyz
        residue = line[17:20].strip()
        if (chain, number) in residues and residues[chain, number] != residue:
            raise ValueError(f"Conflicting residue identity: {key}")
        residues[chain, number] = residue
    if not atoms:
        raise ValueError(f"Empty protein: {path}")
    return Protein(atoms, residues)


def backbone_keys(chains: str = "ABCDEFGH") -> list[Key]:
    """Return every required backbone identity, independently of sequence."""
    return [
        (c, n, a)
        for c in chains
        for n in (range(1, 233) if c in "ABCD" else range(233, 329))
        for a in BACKBONE
    ]


def coordinates(protein: Protein, keys: list[Key]) -> Array:
    """Select every required atom or reject with the complete missing list."""
    missing = [k for k in keys if k not in protein.atoms]
    if missing:
        raise ValueError(f"Missing required atoms ({len(missing)}): {missing}")
    return np.array([protein.atoms[k] for k in keys])


def fit(mobile: Array, reference: Array) -> tuple[Array, Array]:
    """Fit corresponding points using a proper rotation; never reflect."""
    if mobile.shape != reference.shape or mobile.ndim != 2 or mobile.shape[1] != 3:
        raise ValueError("Correspondence must have identical Nx3 shape")
    if len(mobile) < 3 or not np.isfinite([mobile, reference]).all():
        raise ValueError("Fit needs at least three finite points")
    mc, rc = mobile.mean(axis=0), reference.mean(axis=0)
    u, _, vt = np.linalg.svd((mobile - mc).T @ (reference - rc))
    sign = np.diag([1.0, 1.0, np.linalg.det(u @ vt)])
    rotation = u @ sign @ vt
    return rotation, rc - mc @ rotation


def rmsd(mobile: Array, reference: Array) -> float:
    """Return per-atom Euclidean RMSD in the input length unit."""
    return float(np.sqrt(np.mean(np.sum((mobile - reference) ** 2, axis=1))))


def catalytic_keys(alpha: str, beta: str) -> list[Key]:
    """Return all heavy atoms of the six protected catalytic core residues."""
    return [
        (alpha if n < 233 else beta, n, a)
        for n, (_, names) in CORE.items()
        for a in names
    ]


def symmetry_variants(keys: list[Key]) -> list[list[Key]]:
    """Enumerate Phe ring/Asp carboxylate name swaps without reflection.

    Swaps preserve element and connectivity. Asn OD1/ND2 is never swapped.
    """
    groups = []
    for chain, number in dict.fromkeys((c, n) for c, n, _ in keys):
        if number == 113:
            groups.append(
                {
                    (chain, number, a): (chain, number, b)
                    for a, b in zip(
                        ["CD1", "CD2", "CE1", "CE2"],
                        ["CD2", "CD1", "CE2", "CE1"],
                        strict=True,
                    )
                }
            )
        elif number in (272, 274):
            groups.append(
                {
                    (chain, number, a): (chain, number, b)
                    for a, b in [("OD1", "OD2"), ("OD2", "OD1")]
                }
            )
    variants = []
    for choices in product((False, True), repeat=len(groups)):
        mapping = {
            k: v
            for enabled, g in zip(choices, groups, strict=True)
            if enabled
            for k, v in g.items()
        }
        variants.append([mapping.get(k, k) for k in keys])
    return variants


def site_metrics(
    mobile: Protein,
    reference: Protein,
    alpha: str,
    beta: str,
    rotation: Array,
    translation: Array,
) -> dict:
    """Measure catalytic geometry after protein fit and independent site fit.

    Args:
        mobile: Canonical mobile protein.
        reference: Canonical reference protein.
        alpha: Physical alpha chain.
        beta: Physical beta chain.
        rotation: Common protein backbone rotation.
        translation: Common protein backbone translation.

    Returns:
        Named/symmetry-aware RMSD, residue and individual catalytic atom shifts.
    """
    keys = catalytic_keys(alpha, beta)
    for c, n, _ in keys:
        for protein in (mobile, reference):
            if protein.residues.get((c, n)) != CORE[n][0]:
                raise ValueError(f"Catalytic identity mismatch at {c}:{n}")
    m, r = coordinates(mobile, keys), coordinates(reference, keys)
    aligned = m @ rotation + translation
    variants = symmetry_variants(keys)
    best = min(
        range(len(variants)),
        key=lambda i: rmsd(
            coordinates(mobile, variants[i]) @ rotation + translation, r
        ),
    )
    equivalent = coordinates(mobile, variants[best]) @ rotation + translation
    local = []
    for i, variant in enumerate(variants):
        xyz = coordinates(mobile, variant)
        rot, shift = fit(xyz, r)
        local.append((rmsd(xyz @ rot + shift, r), i))
    local_value, local_index = min(local)
    residues = []
    for n in CORE:
        indices = [i for i, key in enumerate(keys) if key[1] == n]
        residues.append(
            {
                "canonical_residue": n,
                "residue": CORE[n][0],
                "rmsd_after_backbone_fit_A": rmsd(equivalent[indices], r[indices]),
            }
        )
    return {
        "site": alpha + beta,
        "atom_count": len(keys),
        "named_after_backbone_fit_A": rmsd(aligned, r),
        "symmetry_after_backbone_fit_A": rmsd(equivalent, r),
        "independent_site_fit_A": local_value,
        "backbone_fit_name_permutation": [list(k) for k in variants[best]],
        "site_fit_name_permutation": [list(k) for k in variants[local_index]],
        "residues": residues,
        "atoms": [
            {
                "chain": c,
                "canonical_residue": n,
                "atom": a,
                "shift_after_backbone_fit_A": float(np.linalg.norm(aligned[i] - r[i])),
            }
            for i, (c, n, a) in enumerate(keys)
        ],
    }


def compare(mobile: Protein, reference: Protein) -> dict:
    """Compare a mapped tetramer, physical protomers and all 24 pair permutations."""
    keys = backbone_keys()
    m, r = coordinates(mobile, keys), coordinates(reference, keys)
    rotation, translation = fit(m, r)
    rows = []
    sites = []
    for alpha, beta in zip("ABCD", "EFGH", strict=True):
        pk = backbone_keys(alpha + beta)
        pm, pr = coordinates(mobile, pk), coordinates(reference, pk)
        rot, shift = fit(pm, pr)
        rows.append(
            {
                "protomer": alpha + beta,
                "atom_count": len(pk),
                "after_tetramer_fit_A": rmsd(pm @ rotation + translation, pr),
                "independent_protomer_fit_A": rmsd(pm @ rot + shift, pr),
            }
        )
        site = site_metrics(mobile, reference, alpha, beta, rotation, translation)
        site["after_independent_protomer_backbone_fit"] = site_metrics(
            mobile, reference, alpha, beta, rot, shift
        )
        sites.append(site)
    sensitivity = []
    for perm in permutations(range(4)):
        mapping = dict(
            zip(
                "ABCDEFGH",
                "".join("ABCD"[i] for i in perm) + "".join("EFGH"[i] for i in perm),
                strict=True,
            )
        )
        xyz = coordinates(mobile, [(mapping[c], n, a) for c, n, a in keys])
        rot, shift = fit(xyz, r)
        sensitivity.append(
            {
                "reference_ABCD_to_mobile": "".join("ABCD"[i] for i in perm),
                "tetramer_backbone_rmsd_A": rmsd(xyz @ rot + shift, r),
            }
        )
    return {
        "backbone_atom_count": len(keys),
        "fixed_pairing_tetramer_backbone_rmsd_A": rmsd(m @ rotation + translation, r),
        "protomer_backbone": rows,
        "catalytic_sites": sites,
        "pair_permutation_sensitivity": sensitivity,
        "best_pair_permutation": min(
            sensitivity, key=lambda d: d["tetramer_backbone_rmsd_A"]
        ),
    }
