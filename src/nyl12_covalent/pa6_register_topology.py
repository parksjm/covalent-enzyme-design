"""Frozen PA6 register-order helpers reused from redesigner-agent.

Source: /data/jpc/code/redesigner-agent/scripts/lib/pa6_register_selection.py
Source SHA-256: 8a2401d6760d69c2a399eb418188318327c56304da4546111b5a336a1aab597c
The five private helpers are copied verbatim. Connectivity is supplied by the
validated MOL2; coordinate-based bond perception is deliberately not invoked.
"""

from __future__ import annotations

from collections import deque
from typing import Any, Mapping, Sequence

from rdkit import Chem

SOURCE_PATH = "/data/jpc/code/redesigner-agent/scripts/lib/pa6_register_selection.py"
SOURCE_SHA256 = "8a2401d6760d69c2a399eb418188318327c56304da4546111b5a336a1aab597c"


def _terminal_carboxylate_like_carbon(mol: Any) -> int:
    candidates: list[tuple[int, int]] = []
    for atom in mol.GetAtoms():
        if atom.GetAtomicNum() != 6:
            continue
        neighbors = list(atom.GetNeighbors())
        oxygen_count = sum(neighbor.GetAtomicNum() == 8 for neighbor in neighbors)
        nitrogen_count = sum(neighbor.GetAtomicNum() == 7 for neighbor in neighbors)
        carbon_count = sum(neighbor.GetAtomicNum() == 6 for neighbor in neighbors)
        if oxygen_count >= 1 and nitrogen_count == 0 and carbon_count >= 1:
            candidates.append((oxygen_count, atom.GetIdx()))
    if not candidates:
        raise ValueError("No terminal carboxylate/ester-like carbon found")
    candidates.sort(reverse=True)
    return candidates[0][1]


def _amide_registers_ordered_from_terminal(
    mol: Any, terminal_idx: int
) -> list[dict[str, str]]:
    distances = _graph_distances(mol, terminal_idx)
    registers: list[tuple[int, dict[str, str]]] = []
    for atom in mol.GetAtoms():
        if atom.GetAtomicNum() != 6:
            continue
        neighbors = list(atom.GetNeighbors())
        oxygens = [neighbor for neighbor in neighbors if neighbor.GetAtomicNum() == 8]
        nitrogens = [neighbor for neighbor in neighbors if neighbor.GetAtomicNum() == 7]
        carbons = [neighbor for neighbor in neighbors if neighbor.GetAtomicNum() == 6]
        if not oxygens or not nitrogens or not carbons:
            continue
        amide_n = nitrogens[0]
        substrate_c = _substrate_carbon_neighbor(amide_n, atom.GetIdx())
        if substrate_c is None:
            continue
        register = {
            "amide_n": _atom_name(amide_n),
            "carbonyl_c": _atom_name(atom),
            "carbonyl_o": _atom_name(oxygens[0]),
            "substrate_c": _atom_name(substrate_c),
            "graph_distance_from_carboxylate_end": str(
                distances.get(atom.GetIdx(), 999999)
            ),
        }
        registers.append((distances.get(atom.GetIdx(), 999999), register))
    registers.sort(key=lambda item: item[0])
    return [register for _, register in registers]


def _substrate_carbon_neighbor(atom: Any, carbonyl_idx: int) -> Any | None:
    for neighbor in atom.GetNeighbors():
        if neighbor.GetIdx() == carbonyl_idx:
            continue
        if neighbor.GetAtomicNum() == 6:
            return neighbor
    return None


def _graph_distances(mol: Any, start_idx: int) -> dict[int, int]:
    distances = {start_idx: 0}
    queue: deque[int] = deque([start_idx])
    while queue:
        idx = queue.popleft()
        atom = mol.GetAtomWithIdx(idx)
        for neighbor in atom.GetNeighbors():
            neighbor_idx = neighbor.GetIdx()
            if neighbor_idx in distances:
                continue
            distances[neighbor_idx] = distances[idx] + 1
            queue.append(neighbor_idx)
    return distances


def _atom_name(atom: Any) -> str:
    info = atom.GetPDBResidueInfo()
    if info is None:
        return f"{atom.GetSymbol()}{atom.GetIdx()}"
    return info.GetName().strip()


def ordered_registers(molecule: Chem.Mol) -> dict[str, dict[str, Any]]:
    """Derive oriented L4 cleavage registers from explicit source connectivity.

    Args:
        molecule: Named MOL2 graph with exactly three internal PA6 amides.

    Returns:
        Source-carbonyl-keyed metadata ordered from the terminal carboxyl end.

    Raises:
        ValueError: Named topology is disconnected, branched or not linear PA6 L4.
    """
    mol = Chem.Mol(molecule)
    for atom in mol.GetAtoms():
        name = atom.GetProp("_TriposAtomName")
        info = Chem.AtomPDBResidueInfo()
        info.SetName(name)
        atom.SetMonomerInfo(info)
    if len(Chem.GetMolFrags(mol)) != 1:
        raise ValueError("PA6 source graph must be connected")
    terminals = [
        a
        for a in mol.GetAtoms()
        if a.GetAtomicNum() == 6
        and sum(n.GetAtomicNum() == 8 for n in a.GetNeighbors()) == 2
        and sum(n.GetAtomicNum() == 6 for n in a.GetNeighbors()) == 1
        and not any(n.GetAtomicNum() == 7 for n in a.GetNeighbors())
    ]
    amino = [
        a
        for a in mol.GetAtoms()
        if a.GetAtomicNum() == 7
        and not any(
            n.GetAtomicNum() == 6
            and any(
                b.GetOtherAtom(n).GetAtomicNum() == 8 and b.GetBondTypeAsDouble() == 2
                for b in n.GetBonds()
            )
            for n in a.GetNeighbors()
        )
    ]
    if len(terminals) != 1 or len(amino) != 1:
        raise ValueError("Require unique carboxyl and amino termini for PA6 L4")
    terminal = _terminal_carboxylate_like_carbon(mol)
    if terminal != terminals[0].GetIdx():
        raise ValueError("Original terminal selector disagrees with audited terminus")
    ordered = _amide_registers_ordered_from_terminal(mol, terminal)
    if len(ordered) != 3:
        raise ValueError("Require three internal PA6 L4 amide registers")
    amino_distances = _graph_distances(mol, amino[0].GetIdx())
    by_name = {_atom_name(a): a.GetIdx() for a in mol.GetAtoms()}
    result = {}
    for index, row in enumerate(ordered, 1):
        c, n = by_name[row["carbonyl_c"]], by_name[row["amide_n"]]
        cut = Chem.RWMol(mol)
        cut.RemoveBond(c, n)
        fragments = Chem.GetMolFrags(cut)
        if len(fragments) != 2:
            raise ValueError("Amide cleavage must split the source graph in two")
        acyl = next(f for f in fragments if c in f)
        leaving = next(f for f in fragments if n in f)
        # A PA6 monomer contributes one nitrogen. Cleavage adds O/H only.
        acyl_count = sum(mol.GetAtomWithIdx(i).GetAtomicNum() == 7 for i in acyl)
        leaving_count = sum(mol.GetAtomWithIdx(i).GetAtomicNum() == 7 for i in leaving)
        if (acyl_count, leaving_count) != (4 - index, index):
            raise ValueError("Graph cleavage contradicts linear PA6 L4 register order")
        result[row["carbonyl_c"]] = {
            "register_index_from_carboxylate_end": index,
            "register_index_from_amino_end": 4 - index,
            "register_terminus_reference": "terminal_carboxyl_carbon",
            "carboxyl_terminus_c": _atom_name(terminals[0]),
            "amino_terminus_n": _atom_name(amino[0]),
            "acyl_fragment_monomers": acyl_count,
            "leaving_fragment_monomers": leaving_count,
            "acyl_fragment_terminus": "original_amino_end",
            "leaving_fragment_terminus": "original_carboxyl_end",
            "graph_distance_from_carboxylate_end": int(
                row["graph_distance_from_carboxylate_end"]
            ),
            "graph_distance_from_amino_end": amino_distances[c],
            "register_is_product_hypothesis": True,
            "register_selection_rule": "terminal_carboxylate_graph_distance",
            "register_implementation_source_sha256": SOURCE_SHA256,
        }
    return result


def annotate_register_rows(
    rows: Sequence[Mapping[str, Any]],
    registers: Mapping[str, Mapping[str, Any]],
    ligand_maps: Mapping[str, Mapping[str, str]] | None = None,
) -> list[dict[str, Any]]:
    """Copy all geometry rows with connectivity registers and optional native names.

    Args:
        rows: Existing rows named in the audited source-MOL2 namespace.
        registers: Metadata from :func:`ordered_registers`.
        ligand_maps: Actual predictor atom names to source names, by ligand.

    Returns:
        Geometry values unchanged, with separate register and local-phi fields.
    """
    output = []
    for row in rows:
        meta = registers[row["carbonyl_c"]]
        phi = float(row["herschlag_phi"])
        item = {
            **row,
            **meta,
            "target_phi_sign": 1,
            "phi_sign": 1 if phi > 0 else -1 if phi < 0 else 0,
            "phi_direction_interpretation": "local_projected_amide_pose_only",
            "catalytic_thr_canonical_position": 233,
            "catalytic_thr_chain": row["site"][1],
        }
        if ligand_maps is not None:
            mapping = ligand_maps[row["ligand"]]
            inverse = {source: actual for actual, source in mapping.items()}
            if len(inverse) != len(mapping):
                raise ValueError("Nonbijective source-to-model ligand atom map")
            for key in ("carbonyl_c", "carbonyl_o", "leaving_n", "acyl_adjacent_c"):
                item[f"model_{key}"] = inverse[row[key]]
        output.append(item)
    return output
