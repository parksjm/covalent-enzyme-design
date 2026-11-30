"""Small synthetic NetCDF trajectory exercises native/all-amide extraction."""

from __future__ import annotations

import json
from pathlib import Path

import numpy as np
import parmed
import pytest
from scipy.io import netcdf_file

from nyl12_covalent import design_md_geometry_producer as producer
from nyl12_covalent.catalytic_alignment import SITE_RESIDUES
from nyl12_covalent.design_md_comparison import digest
from nyl12_covalent.relay_any_amide import Amide, AmideGraph


@pytest.fixture()
def system() -> tuple:
    """Make arbitrary topology numbering and three coherent synthetic amides."""
    rng = np.random.default_rng(9)
    reference = {}
    for _, residue, _ in SITE_RESIDUES:
        for name in ("N", "CA", "C", "O", "CB", "OG1", "ND2", "OD1", "OD2"):
            reference[residue, name] = (
                "N" if name.startswith("N") else "O" if name.startswith("O") else "C",
                rng.normal(size=3) * 2,
            )
    amides = tuple(Amide(f"C{i}", f"O{i}", f"N{i}", f"X{i}") for i in range(3))
    elements = {
        name: element
        for a in amides
        for name, element in (
            (a.carbon, "C"),
            (a.oxygen, "O"),
            (a.nitrogen, "N"),
            (a.adjacent_carbon, "C"),
        )
    }
    graph = AmideGraph(elements, amides, "fixture")
    topology, atoms, maps, rows, inventory = parmed.Structure(), [], {}, [], []
    indices = {}
    for ordinal, (alpha, beta, ligand) in enumerate(
        zip("ABCD", "EFGH", "IJKL", strict=True)
    ):
        offset = np.array([ordinal * 30, 0, 0])
        records = []
        for (residue, name), (element, xyz) in reference.items():
            chain, local = (alpha, residue) if residue < 233 else (beta, residue - 232)
            records.append((chain, local, name, element, xyz + offset))
        maps[ligand] = {name: name for name in elements}
        for i, a in enumerate(amides):
            for name, delta in (
                (a.carbon, [0, 0, 0]),
                (a.oxygen, [1.2, 0, 0]),
                (a.nitrogen, [0, 1.3, 0]),
                (a.adjacent_carbon, [-0.75, -1.3, 0]),
            ):
                records.append(
                    (
                        ligand,
                        1,
                        name,
                        elements[name],
                        offset + np.array(delta) + [0, 0, 8 + i * 4],
                    )
                )
        for chain, residue, name, element, xyz in records:
            atom = parmed.Atom(
                name=name, atomic_number={"C": 6, "N": 7, "O": 8}[element]
            )
            # Each atom has its own topology residue: no assumed Amber offsets.
            topology.add_atom(atom, "MAP", len(topology.atoms) + 1)
            key = chain, residue, name
            indices[key] = atom.idx
            atoms.append(xyz)
            descriptor = {
                "residue_index1": atom.residue.idx + 1,
                "resname": "MAP",
                "atom": name,
            }
            rows.append(
                {
                    "chain": chain,
                    "residue": residue,
                    "name": name,
                    "element": element,
                    "topology": descriptor,
                }
            )
        for role, residue, name in (
            ("nalpha", 1, "N"),
            ("asp272", 40, "OD1"),
            ("asp274", 42, "OD1"),
        ):
            row = next(
                r
                for r in rows
                if (r["chain"], r["residue"], r["name"]) == (beta, residue, name)
            )
            hydrogens = []
            if role == "nalpha":
                owner = topology.atoms[indices[beta, residue, name]]
                for number in (1, 2):
                    hydrogen = parmed.Atom(name=f"H{number}", atomic_number=1)
                    topology.add_atom(hydrogen, "HYD", len(topology.atoms) + 1)
                    topology.bonds.append(parmed.Bond(owner, hydrogen))
                    atoms.append(offset + [0, 0, number])
                    hydrogens.append(hydrogen.name)
            inventory.append(
                {
                    "site": alpha + beta,
                    "role": role,
                    "topology": row["topology"],
                    "hydrogens": hydrogens,
                }
            )
        for a in amides:
            carbon = topology.atoms[indices[ligand, 1, a.carbon]]
            for name in (a.oxygen, a.nitrogen, a.adjacent_carbon):
                topology.bonds.append(
                    parmed.Bond(carbon, topology.atoms[indices[ligand, 1, name]])
                )
    mapping = {
        "atoms": rows,
        "ligand_maps": maps,
        "proton_inventory": inventory,
        "protonation": "fixture",
    }
    return topology, mapping, graph, np.array(atoms), reference


def test_explicit_mapping_native_and_periodic_frame(system: tuple) -> None:
    topology, mapping, graph, xyz, reference = system
    resolved = producer.resolve_mapping(topology, mapping, graph)
    original = producer.measure_frame(
        xyz, np.eye(3) * 200, resolved, mapping, graph, reference
    )
    shifted = xyz.copy()
    shifted[0] += [200, 0, 0]
    wrapped = producer.measure_frame(
        shifted, np.eye(3) * 200, resolved, mapping, graph, reference
    )
    assert len(original) == 48
    assert all(row["native_pass"] for row in original)
    assert [r["d1"] for r in original] == pytest.approx([r["d1"] for r in wrapped])
    assert producer.native_diagnostic(reference, reference)
    with pytest.raises(ValueError, match="Invalid frame"):
        producer.measure_frame(
            xyz * np.nan, np.eye(3), resolved, mapping, graph, reference
        )
    mapping["atoms"].append(mapping["atoms"][0])
    with pytest.raises(ValueError, match="Duplicate"):
        producer.resolve_mapping(topology, mapping, graph)


def test_real_netcdf_production(
    tmp_path: Path, monkeypatch: pytest.MonkeyPatch, system: tuple
) -> None:
    topology, mapping, graph, xyz, reference = system

    def pin(path: Path) -> dict:
        return {"path": str(path), "sha256": digest(path)}

    mapping_path = tmp_path / "mapping.json"
    mapping_path.write_text(json.dumps(mapping))
    retained = tmp_path / "retained.json"
    retained.write_text("{}")
    approved = tmp_path / "approved.json"
    approved.write_text('{"target_phi_sign": 1}')
    trajectory = tmp_path / "production.nc"
    with netcdf_file(str(trajectory), "w") as target:
        for name, size in (("frame", 2), ("atom", len(xyz)), ("spatial", 3)):
            target.createDimension(name, size)
        target.createVariable("coordinates", "d", ("frame", "atom", "spatial"))[:] = [
            xyz,
            xyz,
        ]
        target.createVariable("time", "d", ("frame",))[:] = [510, 520]
        target.createVariable("cell_lengths", "d", ("frame", "spatial"))[:] = [
            [200] * 3
        ] * 2
        target.createVariable("cell_angles", "d", ("frame", "spatial"))[:] = [
            [90] * 3
        ] * 2
    acceptance = tmp_path / "acceptance.json"
    acceptance.write_text(
        json.dumps(
            {
                "scientific_acceptance": True,
                "protocol": {"protonation": "fixture"},
                "seed": 7,
                "input_sha256": {
                    str(retained): digest(retained),
                    str(trajectory): digest(trajectory),
                },
            }
        )
    )
    inputs = {
        key: [pin(retained)] for key in ("topology", "source_graph", "reference_cif")
    }
    inputs.update(
        atom_mapping=[pin(mapping_path)],
        trajectory=[pin(trajectory)],
        md_acceptance=[pin(acceptance)],
        producer_source=[pin(Path(producer.__file__))],
    )
    config = {
        "inputs": inputs,
        "approved_reference": pin(approved),
        "protocol": {"protonation": "fixture"},
        "seed": 7,
        "time_offset_ps": 500,
        "first_time_ps": 10,
        "dt_ps": 10,
        "frames": 2,
        "producer_argv": ["test"],
    }
    monkeypatch.setattr(producer.parmed, "load_file", lambda _: topology)
    monkeypatch.setattr(producer, "load_graph", lambda _: graph)
    monkeypatch.setattr(producer, "_cif_atoms", lambda *args: reference)
    output = tmp_path / "analysis"
    producer.produce(config, output)
    frames = [
        json.loads(line) for line in (output / "frames.jsonl").read_text().splitlines()
    ]
    assert len(frames) == 2 and all(len(frame["rows"]) == 48 for frame in frames)
    assert json.loads((output / "qualification.json").read_text())["mapping_validated"]
    config["frames"] = 3
    with pytest.raises(ValueError, match="frame count"):
        producer.produce(config, tmp_path / "wrong_horizon")
