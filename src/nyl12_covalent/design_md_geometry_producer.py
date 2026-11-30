"""Read-only explicit-mapping trajectory adapter for the all-amide classifier."""

from __future__ import annotations

import json
from importlib.metadata import version
from pathlib import Path
from typing import Any

import numpy as np
import parmed
from scipy.io import netcdf_file

from .catalytic_alignment import BACKBONE, FIT_RESIDUES, SITE_RESIDUES, _cif_atoms
from .catalytic_alignment_geometry import fit_coordinates, state_metrics
from .design_md_comparison import SITES, _artifact, digest
from .leaving_group_relay_mapping import resolve_atom
from .nalpha_water_relay import cell_matrix, minimum_image
from .relay_any_amide import evaluate_model, load_graph


def native_diagnostic(mobile: dict, reference: dict) -> bool:
    """Evaluate established held-out native Thr gates after scaffold alignment.

    Args:
        mobile: Canonical active-site atoms with periodic imaging already applied.
        reference: Approved canonical native reference atoms.

    Returns:
        Diagnostic native-Thr gate, never a catalytic occupancy filter.
    """
    keys = [(res, atom) for _, res, _ in FIT_RESIDUES for atom in BACKBONE]
    rotation, center, target, _ = fit_coordinates(
        np.array([mobile[key][1] for key in keys]),
        np.array([reference[key][1] for key in keys]),
    )
    aligned = {
        key: (element, (point - center) @ rotation + target)
        for key, (element, point) in mobile.items()
    }
    thr = state_metrics(reference, aligned)["thr233_held_out"]
    shifts = thr["heavy_atom_displacements_angstrom"]
    return bool(
        shifts["OG1"] <= 0.75
        and shifts["N"] <= 1.25
        and abs(thr["psi_delta_es_minus_reference_degrees"]) <= 35
        and abs(thr["chi1_delta_es_minus_reference_degrees"]) <= 20
    )


def resolve_mapping(topology: Any, mapping: dict, graph: Any) -> list[tuple]:
    """Resolve normalized evaluator descriptors and check ligand bonds/proton inventories.

    Args:
        topology: Loaded topology containing explicit bonds and hydrogens.
        mapping: Explicit canonical atoms, ligand maps and chemical roles.
        graph: Audited graph-derived internal ligand amides.

    Returns:
        Normalized evaluator atom keys paired with verified topology indices and elements.
    """
    resolved, seen = [], set()
    for row in mapping["atoms"]:
        key = (row["chain"], row["residue"], row["name"])
        index = resolve_atom(topology, row["topology"])
        atom = topology.atoms[index]
        if key in seen or any(index == record[1] for record in resolved):
            raise ValueError("Duplicate canonical or topology atom mapping")
        if atom.element_name.upper() != row["element"].upper():
            raise ValueError("Mapped element differs from topology")
        seen.add(key)
        resolved.append((key, index, atom.element_name))
    lookup = {key: index for key, index, _ in resolved}
    for ligand in "IJKL":
        inverse = {
            source: actual for actual, source in mapping["ligand_maps"][ligand].items()
        }
        for amide in graph.amides:
            atoms = {
                name: topology.atoms[lookup[(ligand, 1, inverse[name])]]
                for name in (
                    amide.carbon,
                    amide.oxygen,
                    amide.nitrogen,
                    amide.adjacent_carbon,
                )
            }
            if any(
                atom not in atoms[amide.carbon].bond_partners
                for name, atom in atoms.items()
                if name != amide.carbon
            ):
                raise ValueError("Source amide connectivity differs from topology")
    expected_roles = {
        (site, role) for site in SITES for role in ("nalpha", "asp272", "asp274")
    }
    if {
        (role["site"], role["role"]) for role in mapping["proton_inventory"]
    } != expected_roles:
        raise ValueError("Explicit four-site terminal/Asp proton inventories required")
    for role in mapping["proton_inventory"]:
        atom = topology.atoms[resolve_atom(topology, role["topology"])]
        owners = (
            [atom]
            if role["role"] == "nalpha"
            else [a for a in atom.residue.atoms if a.atomic_number == 8]
        )
        canonical = (
            role["site"][1],
            1 if role["role"] == "nalpha" else 40 if role["role"] == "asp272" else 42,
            "N" if role["role"] == "nalpha" else "OD1",
        )
        if atom.idx != lookup[canonical]:
            raise ValueError("Chemical role differs from canonical active-site mapping")
        actual = sorted(
            a.name
            for owner in owners
            for a in owner.bond_partners
            if a.atomic_number == 1
        )
        if role["role"] == "nalpha" and len(actual) not in (2, 3):
            raise ValueError(
                "Terminal N must have explicit NH2 or NH3 proton inventory"
            )
        if role["role"] != "nalpha" and len(actual) not in (0, 1):
            raise ValueError("Invalid Asp carboxyl proton inventory")
        if actual != sorted(role["hydrogens"]):
            raise ValueError("Mapped chemical proton inventory differs from topology")
    return resolved


def measure_frame(
    xyz: np.ndarray,
    cell: np.ndarray,
    resolved: list[tuple],
    mapping: dict,
    graph: Any,
    reference: dict,
) -> list[dict]:
    """Measure all 48 pairs with each site imaged around its own catalytic OG1.

    Args:
        xyz: Finite full-system coordinates in topology order.
        cell: Periodic lattice vectors.
        resolved: Verified normalized evaluator-to-topology map.
        mapping: Ligand identities and explicit atom maps.
        graph: Qualified source connectivity.
        reference: Native catalytic reference atoms.

    Returns:
        Complete signed geometry rows including site native diagnostics.
    """
    if (
        not np.isfinite(xyz).all()
        or not np.isfinite(cell).all()
        or np.linalg.det(cell) <= 0
    ):
        raise ValueError("Invalid frame or periodic cell")
    lookup = {key: index for key, index, _ in resolved}
    rows = []
    for site in SITES:
        origin = xyz[lookup[(site[1], 1, "OG1")]]
        local = minimum_image(xyz - origin, cell) + origin
        atoms = {key: (element, local[index]) for key, index, element in resolved}
        geometry = evaluate_model(atoms, mapping["ligand_maps"], graph)
        mobile = {
            (res if chain == site[0] else res + 232, name): value
            for (chain, res, name), value in atoms.items()
            if chain in site
        }
        native = native_diagnostic(mobile, reference)
        rows.extend(
            {**row, "native_pass": native}
            for row in geometry["all_amide_site_rows"]
            if row["site"] == site
        )
    return rows


def produce(config: dict[str, Any], output: Path) -> None:
    """Stream accepted trajectories into a new pinned geometry/qualification pair.

    Args:
        config: Explicit protocol, accepted MD evidence, mapping and input pins.
        output: New directory for geometry and its qualification receipt.
    """
    if (
        json.loads(_artifact(config["approved_reference"]).read_text())[
            "target_phi_sign"
        ]
        != 1
    ):
        raise ValueError("Approved positive-phi reference required")
    pins = {key: list(records) for key, records in config["inputs"].items()}
    modules = (
        "design_md_geometry_producer",
        "design_md_comparison",
        "relay_any_amide",
        "negative_amide_gate",
        "active_site_geometry",
        "nalpha_water_relay",
        "catalytic_alignment",
        "catalytic_alignment_geometry",
        "leaving_group_relay_mapping",
        "matched_wt_occupancy",
        "modular_es_snapshot_selection",
    )
    source_pins = [
        {
            "path": str(Path(__file__).with_name(name + ".py").resolve()),
            "sha256": digest(Path(__file__).with_name(name + ".py")),
        }
        for name in modules
    ]
    if not any(
        Path(record["path"]).resolve() == Path(__file__).resolve()
        for record in pins["producer_source"]
    ):
        raise ValueError("Producer source itself must be pinned")
    pins["producer_source"].extend(source_pins)
    paths = {
        key: [_artifact(record) for record in records] for key, records in pins.items()
    }
    acceptance = json.loads(paths["md_acceptance"][0].read_text())
    if (
        acceptance["scientific_acceptance"] is not True
        or acceptance["protocol"] != config["protocol"]
    ):
        raise ValueError("Accepted MD scientific protocol required")
    if acceptance["seed"] != config["seed"] or acceptance["input_sha256"] != {
        str(path): digest(path)
        for key in ("topology", "trajectory")
        for path in paths[key]
    }:
        raise ValueError("MD acceptance does not bind these exact trajectories/seed")
    topology = parmed.load_file(str(paths["topology"][0]))
    mapping = json.loads(paths["atom_mapping"][0].read_text())
    if mapping["protonation"] != config["protocol"]["protonation"]:
        raise ValueError("Mapping chemical state differs from protocol")
    graph = load_graph(paths["source_graph"][0])
    resolved = resolve_mapping(topology, mapping, graph)
    reference = _cif_atoms(
        paths["reference_cif"][0], "A", {r for _, r, _ in SITE_RESIDUES}
    )
    output.mkdir(parents=True, exist_ok=False)
    geometry = output / "frames.jsonl"
    count = 0
    with geometry.open("x") as stream:
        for trajectory in paths["trajectory"]:
            with netcdf_file(str(trajectory), "r", mmap=True) as source:
                shape = source.variables["coordinates"].shape
                if shape[1:] != (len(topology.atoms), 3):
                    raise ValueError("Trajectory/topology atom counts differ")
                for index in range(shape[0]):
                    time = (
                        float(source.variables["time"][index])
                        - config["time_offset_ps"]
                    )
                    expected = config["first_time_ps"] + count * config["dt_ps"]
                    if not np.isclose(time, expected, atol=1e-6, rtol=0):
                        raise ValueError(
                            "Production time differs from declared cadence"
                        )
                    cell = cell_matrix(
                        np.array(source.variables["cell_lengths"][index]),
                        np.array(source.variables["cell_angles"][index]),
                    )
                    rows = measure_frame(
                        np.array(source.variables["coordinates"][index], dtype=float),
                        cell,
                        resolved,
                        mapping,
                        graph,
                        reference,
                    )
                    stream.write(
                        json.dumps({"time_ps": time, "rows": rows}, allow_nan=False)
                        + "\n"
                    )
                    count += 1
    if count != config["frames"]:
        raise ValueError("Production frame count differs from declared horizon")
    for records in pins.values():
        for record in records:
            _artifact(record)
    receipt = {
        "scientific_acceptance": True,
        "all_four_ligands": True,
        "all_internal_amides": True,
        "periodic_imaging_validated": True,
        "mapping_validated": True,
        "native_thr_role": "diagnostic_only",
        "protocol": config["protocol"],
        "seed": config["seed"],
        "target_phi_sign": 1,
        "approved_reference": config["approved_reference"],
        "geometry": {"path": str(geometry.resolve()), "sha256": digest(geometry)},
        "producer_argv": config["producer_argv"],
        "runtime_versions": {
            name: version(name) for name in ("numpy", "scipy", "ParmEd", "rdkit")
        },
        "evidence": pins,
    }
    (output / "qualification.json").write_text(json.dumps(receipt, indent=2) + "\n")
