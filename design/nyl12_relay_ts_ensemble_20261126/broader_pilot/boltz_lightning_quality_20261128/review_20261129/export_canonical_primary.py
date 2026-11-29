"""Publish canonical inspection exports of the twelve completed primary models."""

from __future__ import annotations

import json
import logging
from pathlib import Path
from typing import Any

from nyl12_covalent.control_inspection import export_control, sha256
from nyl12_covalent.negative_amide_gate import evaluate_signed_amide_gate
from nyl12_covalent import control_inspection, design_pa6_mapping
from nyl12_covalent import inspection_metric_audit, relay_any_amide


OUT = Path(__file__).resolve().parent
ROOT = Path("/data/jpc/covalent-enzyme-design")
PRIMARY = OUT.parent / "primary_comparison"


def read(path: Path) -> Any:
    """Read one explicitly named JSON evidence artifact."""
    return json.loads(path.read_text())


def journal(phase: str, action: str) -> None:
    """Require a successful journal append before dependent work."""
    import subprocess

    subprocess.run(
        [
            str(ROOT / ".venv/bin/python"),
            str(ROOT / "scripts/record_agent_action.py"),
            "--log",
            str(ROOT / "output_agent_actions/20261021.jsonl"),
            "--agent",
            "predictor_canonical_export",
            "--phase",
            phase,
            "--action",
            action,
            "--permission-mode",
            "escalated",
            "--reason",
            "Canonical inspection exports using validated four-L4 conventions",
            "--rollback",
            "Preserve source native models and additive failed exports",
        ],
        check=True,
    )


def main() -> None:
    """Export canonical CIF/PDB and check every native geometry possibility."""
    destination = OUT / "canonical_models"
    if destination.exists():
        raise FileExistsError(destination)
    destination.mkdir()
    config = read(
        ROOT
        / "design/nyl12_ligandmpnn_pilot/boltz_validation/configuration/relaxation.json"
    )
    graph = (
        ROOT
        / "design/nyl12_relay_ts_ensemble_20261126/broader_pilot/prediction_preparation/ligand_graph_manifest.json"
    )
    maps = read(graph)["ligand_atom_maps"]["boltz"]
    summaries = []
    for row in read(PRIMARY / "comparison/model_comparison.json"):
        name = f"{row['candidate']}_seed_{row['actual_seed']}_{row['arm']}"
        case = (
            PRIMARY
            / "cases"
            / row["candidate"]
            / f"actual_seed_{row['actual_seed']}"
            / row["arm"]
        )
        native = read(case / "native_prediction.json")
        assessment = read(case / "assessment.json")
        assert assessment["physically_accepted"]
        assert assessment["protein_pairing"]["physical_pairs"] == dict(
            zip("ABCD", "EFGH", strict=True)
        )
        source = Path(native["prediction_cif"])
        assert sha256(source) == native["output_sha256"][str(source)]
        journal("intent", f"Canonical export {name}; native SHA256 {sha256(source)}")
        result = export_control(
            source,
            maps,
            Path(config["mol2"]),
            Path(config["mapping"]),
            Path(config["release"]),
            destination / name,
        )
        assert result["all48"] == assessment["all48"]
        assert len(result["all48"]) == 48
        assert all(
            v == 0
            for v in result["full_precision_canonical_CIF_metric_max_errors"].values()
        )
        gate = evaluate_signed_amide_gate(result["all48"], target_phi_sign=1)
        assert gate["assigned_ab_count"] == assessment["positive_phi_AB_assigned"]
        atom_map = result["atom_mapping"]
        assert len({tuple(x["mature_local"]) for x in atom_map}) == len(atom_map)
        assert len([x for x in atom_map if x["mature_local"][0] in "IJKL"]) == 132
        for chain in "EFGH":
            thr = next(x for x in atom_map if x["mature_local"] == [chain, 1, "OG1"])
            assert thr["biological_precursor"] == [chain, 233, "OG1"]
        receipt = {
            "candidate": row["candidate"],
            "actual_seed": row["actual_seed"],
            "arm": row["arm"],
            "original_native_cif": str(source),
            "native_sha256": sha256(source),
            "physical_pairs": assessment["protein_pairing"]["physical_pairs"],
            "raw_to_canonical_map": "mapping_and_acceptance.json:atom_mapping",
            "full_precision_geometry_invariant": True,
            "all48_exact_match_to_primary": True,
            "positive_phi_assignment_unchanged": True,
            "scope": "Canonical inspection and reversible modular heavy-atom identity only; no Amber, topology generation or protonation assignment",
        }
        (destination / name / "primary_source_receipt.json").write_text(
            json.dumps(receipt, indent=2) + "\n"
        )
        summaries.append(receipt | {"case_directory": name})
        journal(
            "outcome",
            f"Canonical export accepted {name}; full precision all48 unchanged; mapping SHA256 {sha256(destination / name / 'mapping_and_acceptance.json')}",
        )
    (destination / "summary.json").write_text(json.dumps(summaries, indent=2) + "\n")
    pins = [
        Path(__file__),
        graph,
        ROOT
        / "design/nyl12_ligandmpnn_pilot/boltz_validation/configuration/relaxation.json",
        *[
            Path(m.__file__)
            for m in (
                control_inspection,
                design_pa6_mapping,
                inspection_metric_audit,
                relay_any_amide,
            )
        ],
    ]
    (destination / "source_sha256.json").write_text(
        json.dumps({str(p): sha256(p) for p in pins}, indent=2) + "\n"
    )
    (destination / "README.md").write_text(
        "# Canonical primary controls\n\nTwelve original matched controls, independently exported with the established four-L4 converter. "
        "Use canonical_precursor.cif for full-precision biological numbering (alpha1–232, beta233–328), "
        "canonical_precursor.pdb for inspection, or canonical_mature_local.pdb for beta1–96. "
        "All four PA6 copies retain parameter-compatible source-MOL2 atom names. "
        "mapping_and_acceptance.json provides native→canonical→modular identities, coordinate and all48 metric checks. "
        "canonical_precursor.cif preserves native coordinate precision; PDB rounding is separately audited. "
        "Native positive-phi assignments remain unchanged. No Amber engine, topology or protonation assignment was run.\n"
    )
    files = sorted(p for p in destination.rglob("*") if p.is_file())
    (destination / "MANIFEST.sha256").write_text(
        "".join(f"{sha256(p)}  {p.relative_to(destination)}\n" for p in files)
    )
    logging.info(
        "Published twelve canonical inspection controls; 576 full-precision rows unchanged"
    )


if __name__ == "__main__":
    logging.basicConfig(level=logging.INFO)
    main()
