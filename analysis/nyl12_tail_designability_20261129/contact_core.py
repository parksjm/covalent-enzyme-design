"""Strict residue mapping and minimum-image contact measurements."""

from __future__ import annotations

import itertools
from typing import Any

import numpy as np
from MDAnalysis.lib.distances import distance_array, minimize_vectors

BACKBONE = {"N", "CA", "C", "O", "OXT"}
AA = dict(
    zip(
        "ALA ARG ASN ASP CYS GLN GLU GLY HIS ILE LEU LYS MET PHE PRO SER THR TRP TYR VAL".split(),
        "ARNDCQEGHILKMFPSTWYV",
        strict=True,
    )
)
AA.update(HID="H", HIE="H", HIP="H", CYX="C", ASH="D", GLH="E")


def canonical_residues(universe: Any, expected: str, amber: bool) -> dict:
    """Validate all four mature alpha/beta copies and return canonical map."""
    mapped = {}
    for copy, (alpha, beta) in enumerate(zip("ABCD", "EFGH", strict=True)):
        for chain, start, length, offset in (
            (alpha, copy * 232, 232, 0),
            (beta, 928 + copy * 96, 96, 232),
        ):
            residues = (
                universe.residues[start : start + length]
                if amber
                else universe.select_atoms(f"chainID {chain}").residues
            )
            if len(residues) != length:
                raise ValueError(f"Invalid chain length: {chain} {len(residues)}")
            sequence = "".join(AA[r.resname] for r in residues)
            if sequence != expected[offset : offset + length]:
                raise ValueError(f"Canonical sequence mismatch in {chain}")
            for local, residue in enumerate(residues, 1):
                if not amber and residue.resid != local:
                    raise ValueError(f"Noncanonical local numbering: {chain}")
                mapped[chain, offset + local] = residue
    return mapped


def ligand_groups(universe: Any) -> list:
    """Require complete four-monomer PA6 ligands with 33 heavy atoms."""
    residues = universe.select_atoms("resname P6N P6I P6C").residues
    if len(residues) not in (4, 16):
        raise ValueError(f"Unexpected ligand residue count {len(residues)}")
    groups = []
    for start in range(0, len(residues), 4):
        block = residues[start : start + 4]
        if list(block.resnames) != ["P6N", "P6I", "P6I", "P6C"]:
            raise ValueError("Invalid PA6 L4 monomer ordering")
        group = block.atoms
        if np.count_nonzero(group.masses > 2.5) != 33:
            raise ValueError("PA6 does not contain 33 heavy atoms")
        groups.append(group)
    return groups


def assign_ligands(mapped: dict, groups: list, box: Any) -> list[int]:
    """Fix four ligand identities by minimum total initial scissile-C distance."""
    if len(groups) == 1:
        return [0] * 4
    oxygens = np.array(
        [mapped[c, 233].atoms.select_atoms("name OG1").positions[0] for c in "EFGH"]
    )
    carbons = np.array(
        [g.residues[1].atoms.select_atoms("name C").positions[0] for g in groups]
    )
    distances = distance_array(oxygens, carbons, box=box)
    return list(
        min(
            itertools.permutations(range(4)),
            key=lambda p: sum(distances[i, j] for i, j in enumerate(p)),
        )
    )


def hydrogen_bond(
    donor: np.ndarray, hydrogen: np.ndarray, acceptor: np.ndarray, box: Any
) -> bool:
    """Apply D-A<=3.5, H-A<=2.5 Angstrom and D-H-A>=150 degree gates."""
    vectors = np.array(
        [donor - hydrogen, acceptor - hydrogen, donor - acceptor], dtype=float
    )
    if box is not None:
        vectors = minimize_vectors(vectors, box)
    norms = np.linalg.norm(vectors, axis=1)
    if min(norms[:2]) == 0:
        raise ValueError("Zero-length hydrogen-bond vector")
    cosine = np.dot(vectors[0], vectors[1]) / (norms[0] * norms[1])
    return bool(
        norms[2] <= 3.5 and norms[1] <= 2.5 and cosine <= np.cos(np.deg2rad(150))
    )


def polar_inventory(atoms: Any) -> tuple[list, list]:
    """List N/O donors with bonded H and oxygen acceptors conservatively."""
    donors, acceptors = [], []
    for atom in atoms:
        if atom.name.startswith("O"):
            acceptors.append(atom)
        if atom.name.startswith(("N", "O")):
            for neighbor in atom.bonded_atoms:
                if neighbor.mass < 2.5:
                    donors.append((atom, neighbor))
    return donors, acceptors


def contact_row(
    residue: Any, ligand: Any, box: Any, polar: tuple | None = None
) -> dict:
    """Measure heavy contacts, atom identities, backbone/sidechain and H bonds."""
    protein = residue.atoms[residue.atoms.masses > 2.5]
    heavy = ligand[ligand.masses > 2.5]
    distances = distance_array(protein.positions, heavy.positions, box=box)
    i, j = np.unravel_index(np.argmin(distances), distances.shape)
    atom, other = protein[i], heavy[j]
    row = {
        "resname": residue.resname,
        "minimum_A": float(distances[i, j]),
        "protein_atom": atom.name,
        "closest_part": "backbone" if atom.name in BACKBONE else "sidechain",
        "ligand_atom": f"{other.resid}:{other.resname}:{other.name}",
    }
    for label, flag in (("backbone", True), ("sidechain", False)):
        mask = np.array([(a.name in BACKBONE) == flag for a in protein])
        row[f"{label}_minimum_A"] = float(distances[mask].min()) if mask.any() else None
    row["hbond"] = None
    if polar is not None:
        pd, pa, ld, la = polar
        row["hbond"] = any(
            hydrogen_bond(d.position, h.position, a.position, box)
            for donors, acceptors in ((pd, la), (ld, pa))
            for d, h in donors
            for a in acceptors
        )
    return row
