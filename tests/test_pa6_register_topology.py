"""Check reused register ordering against topology, never atom-name order."""

from __future__ import annotations

import ast
from copy import deepcopy
from pathlib import Path

import pytest
from rdkit import Chem

from nyl12_covalent import pa6_register_topology as target
from nyl12_covalent.relay_any_amide import load_graph

SOURCE = (
    Path(__file__).resolve().parents[1] / "tests/fixtures/pa6_l4_connectivity_only.mol2"
)


def molecule() -> Chem.Mol:
    """Read the actual audited connectivity and names."""
    mol = Chem.MolFromMol2File(str(SOURCE), removeHs=False, sanitize=True)
    assert mol is not None
    return mol


def test_actual_l4_registers_and_oriented_products() -> None:
    result = target.ordered_registers(molecule())
    assert list(result) == ["C55", "C54", "C52"]
    for index, carbon in enumerate(result, 1):
        row = result[carbon]
        assert row["register_index_from_carboxylate_end"] == index
        assert row["register_index_from_amino_end"] == 4 - index
        assert row["acyl_fragment_monomers"] == 4 - index
        assert row["leaving_fragment_monomers"] == index
        assert row["carboxyl_terminus_c"] == "C53"
        assert row["amino_terminus_n"] == "N56"
        assert row["acyl_fragment_terminus"] == "original_amino_end"
        assert row["leaving_fragment_terminus"] == "original_carboxyl_end"
    assert load_graph(SOURCE).registers == result


def test_reverse_indices_and_permuted_names_preserve_chemical_order() -> None:
    mol = molecule()
    expected = target.ordered_registers(mol)
    rename = {
        a.GetProp("_TriposAtomName"): f"Q{a.GetIdx():02d}" for a in mol.GetAtoms()
    }
    for atom in mol.GetAtoms():
        atom.SetProp("_TriposAtomName", rename[atom.GetProp("_TriposAtomName")])
    mol = Chem.RenumberAtoms(mol, list(reversed(range(mol.GetNumAtoms()))))
    result = target.ordered_registers(mol)
    assert list(result) == [rename[c] for c in expected]
    for name, row in expected.items():
        actual = result[rename[name]]
        for key, value in row.items():
            assert actual[key] == (
                rename[value] if key.endswith(("_c", "_n")) else value
            )


def test_rows_preserve_metrics_and_show_both_namespaces() -> None:
    graph = load_graph(SOURCE)
    rows = [
        {
            "site": "AE",
            "ligand": "I",
            "carbonyl_c": "C54",
            "carbonyl_o": "O49",
            "leaving_n": "N59",
            "acyl_adjacent_c": "C62",
            "herschlag_phi": phi,
            "d1": 3.1,
        }
        for phi in (-85.0, 0.0, 90.0)
    ]
    original = deepcopy(rows)
    maps = {"I": {f"X{i}": name for i, name in enumerate(graph.elements)}}
    output = target.annotate_register_rows(rows, graph.registers, maps)
    assert rows == original
    assert [r["phi_sign"] for r in output] == [-1, 0, 1]
    for row, old in zip(output, rows, strict=True):
        assert all(row[k] == value for k, value in old.items())
        assert maps["I"][row["model_carbonyl_c"]] == "C54"
        assert row["target_phi_sign"] == 1
        assert row["catalytic_thr_canonical_position"] == 233
    with pytest.raises(ValueError, match="Nonbijective"):
        target.annotate_register_rows(
            rows, graph.registers, {"I": {"a": "C54", "b": "C54"}}
        )


def test_helpers_are_original_implementation() -> None:
    original_path = Path(target.SOURCE_PATH)
    if not original_path.exists():
        pytest.skip("Original sibling repository unavailable")
    original = {
        node.name: ast.dump(node, include_attributes=False)
        for node in ast.parse(original_path.read_text()).body
        if isinstance(node, ast.FunctionDef) and node.name.startswith("_")
    }
    current = ast.parse(Path(target.__file__).read_text())
    for node in current.body:
        if isinstance(node, ast.FunctionDef) and node.name in original:
            assert ast.dump(node, include_attributes=False) == original[node.name]


def test_invalid_connectivity_and_termini_fail() -> None:
    mol = molecule()
    disconnected = Chem.CombineMols(mol, Chem.MolFromSmiles("C"))
    disconnected.GetAtomWithIdx(disconnected.GetNumAtoms() - 1).SetProp(
        "_TriposAtomName", "QQ"
    )
    with pytest.raises(ValueError, match="connected"):
        target.ordered_registers(disconnected)
    no_terminus = Chem.MolFromSmiles("CCCC")
    for atom in no_terminus.GetAtoms():
        atom.SetProp("_TriposAtomName", f"X{atom.GetIdx()}")
    with pytest.raises(ValueError, match="unique"):
        target.ordered_registers(no_terminus)
    no_amide = Chem.MolFromSmiles("NCCCCCC(=O)O")
    for atom in no_amide.GetAtoms():
        atom.SetProp("_TriposAtomName", f"X{atom.GetIdx()}")
    with pytest.raises(ValueError, match="three internal"):
        target.ordered_registers(no_amide)
    with pytest.raises(ValueError, match="No terminal"):
        target._terminal_carboxylate_like_carbon(Chem.MolFromSmiles("NCC"))


def test_original_name_and_substituent_helpers() -> None:
    mol = Chem.MolFromSmiles("NC=O")
    assert target._substrate_carbon_neighbor(mol.GetAtomWithIdx(0), 1) is None
    assert target._atom_name(mol.GetAtomWithIdx(0)) == "N0"


def test_exact_full06_full10_all_four_sites() -> None:
    """Preserve original numeric observations and both nearest/selected registers."""
    import json

    from nyl12_covalent.negative_amide_gate import evaluate_signed_amide_gate

    fixture = json.loads(
        (
            Path(__file__).parent / "fixtures/pa6_inspection_register_examples.json"
        ).read_text()
    )
    graph = load_graph(SOURCE)
    for example in fixture["examples"]:
        original = deepcopy(example["all48"])
        enriched = target.annotate_register_rows(
            original, graph.registers, example["native_to_source_atom_maps"]
        )
        gate = evaluate_signed_amide_gate(enriched, target_phi_sign=1)
        assert gate["assigned_ab_count"] == 4
        for selected in gate["assigned"]:
            site = selected["site"]
            closest = min(
                (row for row in enriched if row["site"] == site),
                key=lambda row: row["d1"],
            )
            for kind, actual in (
                ("closest", closest),
                ("positive_AB_selected", selected),
            ):
                expected = example["expected_sites"][site][kind]
                assert {key: actual[key] for key in expected} == expected
        assert original == example["all48"]
