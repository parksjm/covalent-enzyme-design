"""Read-only native confidence, full-PAE, chemistry and four-site assessment."""

from __future__ import annotations

import json
import os
from pathlib import Path
import subprocess
from typing import Any

import numpy as np

from campaign_common import THREAD_ENV, write
from confidence_metrics import four_sites, summarize


def assess(config: dict, receipt: dict, provider: dict, work: Path) -> dict[str, Any]:
    """Assess one completed native output without Amber or a pose fallback.

    Args:
        config: Explicit source-pinned campaign processing configuration.
        receipt: Completed native process receipt.
        provider: Native-route MSA/input readiness receipt.
        work: Independent case artifact directory.

    Returns:
        Separate process, physical validity, raw confidence and site evidence.
    """
    from nyl12_covalent.af3_postprocess import read_atom_sites
    from nyl12_covalent.ipsae2_prepare import physical_pairing
    from nyl12_covalent.negative_amide_gate import evaluate_signed_amide_gate
    from nyl12_covalent.relay_any_amide import evaluate_model, load_graph
    from nyl12_covalent.relay_broad_prediction_io import audit_prediction
    import importlib.util

    candidate = receipt["candidate"]
    source = Path(receipt["prediction_cif"])
    stem = source.stem
    confidence = json.loads((source.parent / f"confidence_{stem}.json").read_text())
    with np.load(source.parent / f"pae_{stem}.npz", allow_pickle=False) as archive:
        pae = archive["pae"]
        if pae.ndim != 2 or pae.shape[0] != pae.shape[1] or not np.isfinite(pae).all():
            raise ValueError("Full finite square PAE output required")
        pae_summary = {
            "shape": list(pae.shape),
            "mean_A": float(pae.mean()),
            "min_A": float(pae.min()),
            "max_A": float(pae.max()),
        }
    from confidence_metrics import SCALARS

    partial = {
        "candidate": candidate,
        "actual_seed": receipt["actual_seed"],
        "arm": receipt["arm"],
        "prediction_exit_status": receipt["exit_status"],
        "confidence": {key: confidence[key] for key in SCALARS},
        "raw_confidence": confidence,
        "full_PAE_summary": pae_summary,
    }
    write(work / "confidence_native.json", partial)
    atoms = read_atom_sites(source)
    sequences = provider["sequences"][candidate]
    graph_manifest = json.loads(Path(config["ligand_graph_manifest"]).read_text())
    maps = graph_manifest["ligand_atom_maps"]["boltz"]
    identity = audit_prediction(
        source, sequences["alpha"], sequences["beta"], maps["I"]
    )
    qc_path = work / "chemical_QC.json"
    with (work / "chemical_QC.log").open("x") as log:
        qc = subprocess.run(
            [
                config["project_python"],
                config["chemical_gate"],
                "--input",
                str(source),
                "--output",
                str(qc_path),
            ],
            env={**os.environ, **THREAD_ENV, "CUDA_VISIBLE_DEVICES": ""},
            stdout=log,
            stderr=subprocess.STDOUT,
            check=False,
        )
    chemistry = json.loads(qc_path.read_text())
    if qc.returncode not in (0, 2) or (qc.returncode == 0) != chemistry["accepted"]:
        raise RuntimeError("Chemical QC process/receipt mismatch")
    spec = importlib.util.spec_from_file_location(
        "native_assembly", config["assembly_module"]
    )
    if spec is None or spec.loader is None:
        raise ImportError(config["assembly_module"])
    module = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(module)
    assembly = module.graph_from_coordinates(
        {
            chain: np.asarray([a.xyz for a in atoms if a.chain == chain])
            for chain in "ABCDEFGH"
        }
    )
    clash_spec = importlib.util.spec_from_file_location(
        "native_clash", config["clash_module"]
    )
    if clash_spec is None or clash_spec.loader is None:
        raise ImportError(config["clash_module"])
    clash_module = importlib.util.module_from_spec(clash_spec)
    clash_spec.loader.exec_module(clash_module)
    clashes = clash_module.raw_clashes(atoms)
    physical = (
        identity["software_graph_acceptance"]
        and chemistry["accepted"]
        and assembly["connected"]
        and clashes["accepted"]
    )
    partial.update(
        native_identity=identity,
        chemical_QC_accepted=chemistry["accepted"],
        chemical_violation_counts=chemistry["violation_counts"],
        assembly_connected=assembly["connected"],
        raw_clashes=clashes,
        physically_accepted=physical,
    )
    write(work / "confidence_native.json", partial)
    pair = physical_pairing(source, Path(config["pairing_adapter"]))
    beta = {
        partner: "EFGH"[index]
        for index, (_, partner) in enumerate(sorted(pair["physical_pairs"].items()))
    }
    geometry = evaluate_model(
        {
            (beta.get(a.chain, a.chain), a.sequence, a.name): (a.element, a.xyz)
            for a in atoms
        },
        maps,
        load_graph(Path(config["ligand_mol2"])),
    )
    signed = evaluate_signed_amide_gate(
        geometry["all_amide_site_rows"], target_phi_sign=1
    )
    record_path = (
        source.parents[2]
        / "processed/records"
        / f"{Path(receipt['command'][2]).stem}.json"
    )
    record = json.loads(record_path.read_text())
    chains = {row["chain_name"]: str(row["chain_id"]) for row in record["chains"]}
    global_scores, per_chain = summarize(confidence, atoms)
    sites = four_sites(
        geometry["all_amide_site_rows"],
        signed,
        confidence,
        chains,
        pair["physical_pairs"],
        per_chain,
        physical,
    )
    report = {
        "candidate": candidate,
        "actual_seed": receipt["actual_seed"],
        "arm": receipt["arm"],
        "prediction_exit_status": receipt["exit_status"],
        "native_identity": identity,
        "chemical_QC_accepted": chemistry["accepted"],
        "chemical_violation_counts": chemistry["violation_counts"],
        "raw_clashes": clashes,
        "assembly_connected": assembly["connected"],
        "physically_accepted": physical,
        "positive_phi_AB_assigned": signed["assigned_ab_count"] if physical else None,
        "raw_diagnostic_positive_phi_AB": signed["assigned_ab_count"],
        "confidence": global_scores,
        "native_chain_confidence": per_chain,
        "raw_confidence": confidence,
        "full_PAE_summary": pae_summary,
        "sites": sites,
        "all48": geometry["all_amide_site_rows"],
        "protein_pairing": pair,
        "ipSAE2": "Not launched in this native-first comparison",
        "interpretation": "Native confidence is not substrate accuracy or experimental activity; chemically invalid pose values are diagnostic only. Two workflow factors differ.",
    }
    write(work / "assessment.json", report)
    return report
