"""Enrich inspection tables from existing graph and native atom-map receipts."""

from __future__ import annotations

import hashlib
import json
from pathlib import Path
from typing import Any

from .pa6_register_topology import annotate_register_rows
from .relay_any_amide import load_graph

GRAPH = Path(__file__).resolve().parents[2] / (
    "design/nyl12_ligandmpnn_pilot/boltz_validation/configuration/whole_l4_source.mol2"
)
GRAPH_SHA = "77785fae1b6d4cf4173b28cde5113faddfa8d47a581b109aa526618887c8da61"


def enrich(result: dict[str, Any], amber: dict[str, Any]) -> None:
    """Add selected and nearest register diagnostics without changing old geometry.

    Args:
        result: Qualified mutable model row with four selected physical sites.
        amber: Exact accepted endpoint report with original receipt paths.
    """
    if hashlib.sha256(GRAPH.read_bytes()).hexdigest() != GRAPH_SHA:
        raise ValueError("PA6 register graph identity changed")
    graph = load_graph(GRAPH)
    geometry_path = Path(amber["relaxed_pdb"]).parent / "geometry_any_amide.json"
    native_path = (
        Path(amber["receipt"]).parent / "amber/native_identity_acceptance.json"
    )
    geometry = json.loads(geometry_path.read_text())
    if geometry["source_graph_sha256"] != GRAPH_SHA:
        raise ValueError("Geometry was measured against a different substrate graph")
    native = json.loads(native_path.read_text())
    rows = annotate_register_rows(
        geometry["all_amide_site_rows"], graph.registers, native["ligand_atom_maps"]
    )
    for row in rows:
        for key in ("carbonyl_c", "carbonyl_o", "leaving_n", "acyl_adjacent_c"):
            row[f"native_{key}"] = row[f"model_{key}"]
            row[f"source_{key}"] = row[key]
        row["coordinate_stage"] = "Amber_relaxed"
    if len(rows) != 48:
        raise ValueError("Expected all three amides, four ligands and four sites")
    names = set()
    for line in Path(result["source_pdb"]).read_text().splitlines():
        if line.startswith(("ATOM  ", "HETATM")) and line[21] in "IJKL":
            names.add((line[21], line[12:16].strip()))
    metadata = [k for k in rows[0] if k not in geometry["all_amide_site_rows"][0]]
    for site in ("AE", "BF", "CG", "DH"):
        selected = [
            r
            for r in rows
            if r["site"] == site
            and r["ligand"] == result[f"{site}_ligand"]
            and r["carbonyl_c"] == result[f"{site}_carbonyl_c"]
        ]
        if len(selected) != 1:
            raise ValueError("Nonunique selected amide register")
        selected = selected[0]
        nearest = min(
            (r for r in rows if r["site"] == site),
            key=lambda r: (r["d1"], r["ligand"], r["carbonyl_c"]),
        )
        for prefix, row in [(site, selected), (site + "_nearest", nearest)]:
            if (row["ligand"], row["carbonyl_c"]) not in names:
                raise ValueError("Canonical inspection atom name absent from PDB")
            for key in metadata:
                result[f"{prefix}_{key}"] = row[key]
            result[f"{prefix}_inspection_carbonyl_c"] = row["carbonyl_c"]
            result[f"{prefix}_native_carbonyl_c"] = row["model_carbonyl_c"]
            result[f"{prefix}_source_carbonyl_c"] = row["carbonyl_c"]
            result[f"{prefix}_register_label"] = (
                f"L4->L{row['register_index_from_carboxylate_end']}"
            )
            result[f"{prefix}_register_label_convention"] = (
                "L4->Lj; j is carboxyl-side fragment monomer count"
            )
            result[f"{prefix}_products_acyl_leaving"] = (
                f"{row['acyl_fragment_monomers']}+{row['leaving_fragment_monomers']}"
            )
        for key in ["ligand", "carbonyl_c", "herschlag_phi", "d1"]:
            result[f"{site}_nearest_{key}"] = nearest[key]
        for key in ["d1", "herschlag_phi"]:
            if float(result[f"{site}_{key}"]) != float(selected[key]):
                raise ValueError(
                    "Selected historical geometry differs from exact source"
                )
    result["register_graph_sha256"] = GRAPH_SHA
    result["register_geometry_source_sha256"] = hashlib.sha256(
        geometry_path.read_bytes()
    ).hexdigest()
    result["register_native_mapping_sha256"] = hashlib.sha256(
        native_path.read_bytes()
    ).hexdigest()
    result["register_all_amides"] = rows
