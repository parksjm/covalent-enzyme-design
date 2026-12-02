"""Gate new steered native predictions before isolated phase2 postprocessing."""

from __future__ import annotations

import hashlib
import json
from pathlib import Path
import sys
from typing import Any

import numpy as np
from scipy.spatial import cKDTree

from nyl12_covalent.af3_postprocess import AtomSite, read_atom_sites
from nyl12_covalent.relay_broad_prediction_io import audit_prediction

sys.path.insert(0, str(Path(__file__).resolve().parents[2]))
from assembly_graph import native_protein_graph  # noqa: E402

CONTROL_ROOT = Path(__file__).resolve().parents[1]


def raw_clashes(sites: list[AtomSite]) -> dict[str, Any]:
    """Count all native interchain heavy-atom pairs strictly below one Angstrom.

    Args:
        sites: Unmodified heavy-atom records from the sole native model.

    Returns:
        Pair count and bounded examples across protein and ligand chains.

    Raises:
        ValueError: No atoms or nonfinite Cartesian coordinates were supplied.
    """
    xyz = np.asarray([s.xyz for s in sites])
    if not len(sites) or not np.isfinite(xyz).all():
        raise ValueError("Require finite nonempty native heavy atoms")
    pairs = cKDTree(xyz).query_pairs(1.0, output_type="ndarray")
    pairs = [
        (int(i), int(j))
        for i, j in pairs
        if sites[i].chain != sites[j].chain
        and float(np.sum((xyz[i] - xyz[j]) ** 2)) < 1.0
    ]
    return dict(
        threshold_angstrom=1.0,
        interchain_heavy_pairs_below_threshold=len(pairs),
        accepted=not pairs,
        examples=[
            {
                "a": [sites[i].chain, sites[i].sequence, sites[i].name],
                "b": [sites[j].chain, sites[j].sequence, sites[j].name],
                "distance": float(np.linalg.norm(xyz[i] - xyz[j])),
            }
            for i, j in pairs[:20]
        ],
    )


def inspect_case(
    raw_cif: Path, case_input: Path, ligand_graph: Path, output: Path
) -> dict[str, Any]:
    """Validate a fresh steered native model and retain acceptance or failure.

    Args:
        raw_cif: Completed native CIF inside this campaign's steering controls.
        case_input: Fresh phase2 case JSON pointing to the steered runs directory.
        ligand_graph: Approved L4 atom-map manifest used for all original cases.
        output: New directory for the immutable native gate receipt.

    Returns:
        Source hashes, identity audit, native clash audit and contact graph.

    Raises:
        ValueError: Provenance, atom identity, clashes or connectivity fail.
        FileExistsError: A gate receipt already exists; reruns require a new path.
    """
    output.mkdir(parents=True, exist_ok=True)
    destination = output / "native_gate.json"
    if destination.exists():
        raise FileExistsError(destination)
    receipt: dict[str, Any] = dict(
        accepted=False, raw_cif=str(raw_cif), case_input=str(case_input)
    )
    try:
        source = raw_cif.resolve(strict=True)
        case = json.loads(case_input.read_text())
        if not source.is_relative_to(CONTROL_ROOT.resolve()):
            raise ValueError("Require new native CIF within steering_controls")
        if not source.is_relative_to(Path(case["remote_output"]).resolve()):
            raise ValueError("Fresh case remote_output does not contain new native CIF")
        receipt["input_sha256"] = {
            str(p): hashlib.sha256(p.read_bytes()).hexdigest()
            for p in [raw_cif, case_input, ligand_graph]
        }
        maps = json.loads(ligand_graph.read_text())["ligand_atom_maps"]["boltz"]
        if set(maps) != set("IJKL") or any(m != maps["I"] for m in maps.values()):
            raise ValueError(
                "Require common approved native atom map for all four L4 copies"
            )
        receipt["identity"] = audit_prediction(
            source, case["sequences"]["alpha"], case["sequences"]["beta"], maps["I"]
        )
        receipt["clashes"] = raw_clashes(read_atom_sites(source))
        receipt["protein_contact_graph"] = native_protein_graph(source)
        if not receipt["clashes"]["accepted"]:
            raise ValueError("Native interchain heavy-atom clash gate failed")
        if not receipt["protein_contact_graph"]["connected"]:
            raise ValueError("Native eight-protein-chain contact graph disconnected")
        receipt["accepted"] = True
    except (ValueError, KeyError, OSError) as exc:
        receipt["error_type"] = type(exc).__name__
        receipt["error"] = str(exc)
        destination.write_text(json.dumps(receipt, indent=2, allow_nan=False) + "\n")
        raise
    destination.write_text(json.dumps(receipt, indent=2, allow_nan=False) + "\n")
    return receipt


def main() -> None:
    """Run the native gate with explicit source, case, ligand and receipt paths."""
    import argparse

    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("raw_cif", type=Path)
    parser.add_argument("case_input", type=Path)
    parser.add_argument("ligand_graph", type=Path)
    parser.add_argument("output", type=Path)
    args = parser.parse_args()
    inspect_case(args.raw_cif, args.case_input, args.ligand_graph, args.output)


if __name__ == "__main__":
    main()
