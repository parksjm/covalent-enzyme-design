"""Confidence survives pose failure; nontrivial native pairing remains explicit."""

import json
from pathlib import Path
import sys
from types import SimpleNamespace

import numpy as np
import pytest

sys.path.insert(0, str(Path(__file__).parent))
import assess_case as module  # noqa: E402
from test_campaign import confidence, geometry  # noqa: E402


@pytest.mark.parametrize("geometry_failure", [False, True])
def test_assessment_and_preserved_confidence(
    tmp_path: Path, monkeypatch: pytest.MonkeyPatch, geometry_failure: bool
) -> None:
    from nyl12_covalent import (
        af3_postprocess,
        ipsae2_prepare,
        negative_amide_gate,
        relay_any_amide,
        relay_broad_prediction_io,
    )

    source = tmp_path / "runs/boltz_results_WT/predictions/WT/WT_model_0.cif"
    source.parent.mkdir(parents=True)
    source.write_text("native CIF")
    (source.parent / "confidence_WT_model_0.json").write_text(json.dumps(confidence()))
    np.savez(source.parent / "pae_WT_model_0.npz", pae=np.ones((12, 12)))
    records = source.parents[2] / "processed/records"
    records.mkdir(parents=True)
    (records / "WT.json").write_text(
        json.dumps(
            {
                "chains": [
                    {"chain_name": chain, "chain_id": i}
                    for i, chain in enumerate("ABCDEFGHIJKL")
                ]
            }
        )
    )
    graph = tmp_path / "graph.json"
    graph.write_text(
        json.dumps({"ligand_atom_maps": {"boltz": {chain: {} for chain in "IJKL"}}})
    )
    assembly = tmp_path / "assembly.py"
    assembly.write_text(
        'def graph_from_coordinates(chains):\n    return {"connected": True}\n'
    )
    clash = tmp_path / "clash.py"
    clash.write_text('def raw_clashes(atoms):\n    return {"accepted": True}\n')
    config = {
        "ligand_graph_manifest": str(graph),
        "project_python": "python",
        "chemical_gate": "qc.py",
        "assembly_module": str(assembly),
        "clash_module": str(clash),
        "pairing_adapter": "pair.py",
        "ligand_mol2": "ligand.mol2",
    }
    receipt = {
        "candidate": "WT",
        "prediction_cif": str(source),
        "actual_seed": 2026112801,
        "arm": "upstream_server",
        "exit_status": 0,
        "command": ["boltz", "predict", "WT.yaml"],
    }
    provider = {"sequences": {"WT": {"alpha": "A", "beta": "T"}}}
    atoms = [
        SimpleNamespace(
            chain=chain,
            confidence=80.0,
            sequence=1,
            name="CA",
            element="C",
            xyz=(float(i), 0.0, 0.0),
        )
        for i, chain in enumerate("ABCDEFGHIJKL")
    ]
    monkeypatch.setattr(af3_postprocess, "read_atom_sites", lambda path: atoms)
    monkeypatch.setattr(
        relay_broad_prediction_io,
        "audit_prediction",
        lambda *args: {"software_graph_acceptance": True},
    )

    def qc(argv: list, **kwargs: object) -> object:
        Path(argv[argv.index("--output") + 1]).write_text(
            '{"accepted": true, "violation_counts": {}}'
        )
        return SimpleNamespace(returncode=0)

    monkeypatch.setattr(module.subprocess, "run", qc)
    pairing = dict(zip("ABCD", "HGFE", strict=True))

    def pairs(*args: object) -> dict:
        if geometry_failure:
            raise RuntimeError("explicit pose failure")
        return {"physical_pairs": pairing}

    monkeypatch.setattr(ipsae2_prepare, "physical_pairing", pairs)
    all48, signed = geometry()
    monkeypatch.setattr(relay_any_amide, "load_graph", lambda path: {})
    monkeypatch.setattr(
        relay_any_amide, "evaluate_model", lambda *args: {"all_amide_site_rows": all48}
    )
    monkeypatch.setattr(
        negative_amide_gate,
        "evaluate_signed_amide_gate",
        lambda *args, **kwargs: signed,
    )
    if geometry_failure:
        with pytest.raises(RuntimeError):
            module.assess(config, receipt, provider, tmp_path)
        partial = json.loads((tmp_path / "confidence_native.json").read_text())
        assert partial["confidence"]["ptm"] == 0.5 and partial["chemical_QC_accepted"]
    else:
        result = module.assess(config, receipt, provider, tmp_path)
        assert result["physically_accepted"] and result["positive_phi_AB_assigned"] == 4
        assert result["sites"][0]["native_beta"] == "H"
        assert result["raw_clashes"]["accepted"]
        assert (tmp_path / "assessment.json").exists()
