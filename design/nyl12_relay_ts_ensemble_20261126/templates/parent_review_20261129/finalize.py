"""Finalize three-state review after all native qualification controls pass."""

from __future__ import annotations

import hashlib
import json
from pathlib import Path

HERE = Path(__file__).resolve().parent
OLD = HERE.parent / "peak_bin_review_20261128"


def read(path: Path) -> dict | list:
    """Read authoritative JSON evidence."""
    return json.loads(path.read_text())


def sha(path: Path) -> str:
    """Return a file SHA256 digest."""
    return hashlib.sha256(path.read_bytes()).hexdigest()


def main() -> None:
    """Require complete controls and retain exact source and policy references."""
    qual = HERE / "native_ligandmpnn_qualification"
    for name in [
        "qualification.json",
        "model_feature_controls.json",
        "full_forward_acceptance.json",
    ]:
        assert read(qual / name)["accepted"]
    verification = read(HERE / "independent_restart_verification.json")
    assert verification["coordinate_and_proton_gate_passed"]
    audited = read(HERE / "old_parent_audit.json")
    plateau = read(HERE / "later_shoulder_export.json")
    support = read(HERE / "support.json")
    latest = Path(
        "/data/jpc/covalent-enzyme-design/qmmm/pa6_flipped_model30/12_nterminal_relay/umbrella_sampling/full_path_300K/analysis/latest122_review_20261129_1424"
    )
    latest_sources = read(latest / "sources.json")

    def old_record(index: int, role: str, name: str) -> dict:
        """Reference an unchanged already qualified native parent."""
        row = audited[index]
        parent = row["parent"]
        state = next(
            s for s in latest_sources["states"] if s["state_id"] == parent["state_id"]
        )
        return dict(
            role=role,
            id=name,
            BGP_s=row["BGP_s"],
            hard_s=row["hard_s"],
            source=parent,
            export=row["export"],
            ligandmpnn_pdb=str(
                OLD / "native_ligandmpnn_qualification" / name / "ligandmpnn_input.pdb"
            ),
            native_qualification_complete=True,
            source_production_horizon_ps=state["production_horizon_ps"],
            caveat="Reuse accepted native coordinates; no new extraction or optimization",
        )

    selected = [
        old_record(0, "actual_BGP_maximum", "maximum_bin_primary_01"),
        old_record(3, "earlier_addition_shoulder", "earlier_shoulder_primary_04"),
    ]
    row = plateau["selected"]
    selected.append(
        dict(
            role="later_tetrahedral_like_shoulder",
            id="later_shoulder_provisional",
            BGP_s=row["BGP_s"],
            hard_s=row["hard_s"],
            source=row,
            export=plateau,
            ligandmpnn_pdb=str(
                qual / "later_shoulder_provisional/ligandmpnn_input.pdb"
            ),
            native_qualification_complete=True,
            independently_verified_five_distances_A=verification["five_distances_A"],
            selection_method="Actual-frame weighted three-CV medoid of BGP [.55,.6); full-pocket global medoid not established",
        )
    )
    plan = read(
        OLD / "native_ligandmpnn_qualification/generation_plan_review_ready.json"
    )
    plan.update(
        approved_for_launch=False,
        templates=[
            dict(id=s["id"], role=s["role"], pdb=s["ligandmpnn_pdb"]) for s in selected
        ],
        scientific_scope="One actual latest BGP peak plus two chemically distinct provisional shoulders; exploratory fixed-backbone sequence design only; no TS/barrier improvement claim",
        native_input_qualification_complete=True,
        qualification_receipts=dict(
            old=str(OLD / "native_ligandmpnn_qualification/readiness.json"),
            new=[
                str(qual / n)
                for n in [
                    "qualification.json",
                    "model_feature_controls.json",
                    "full_forward_acceptance.json",
                ]
            ],
        ),
        ligands_per_US_parent=1,
        ligands_per_future_approved_prediction_control=4,
        target_phi_sign=1,
        coordinate_symmetry_imposed=False,
        sequence_symmetry="four-copy ties at all mutable positions",
        RFD3=False,
        current_pool_12_unchanged=True,
        policy="Prepared review only; no generation launched",
    )
    report = dict(
        status="Three provisional physical-state inputs ready for a bounded exploratory generation decision",
        latest_dataset=str(latest),
        latest_dataset_frames=139200,
        latest_histories=122,
        selected=selected,
        qualified_peak_reserves=[
            old_record(1, "peak_reserve", "maximum_bin_validation_02"),
            old_record(2, "peak_reserve", "maximum_bin_validation_03"),
        ],
        support=support,
        qualification_complete=True,
        ligands_per_US_parent=1,
        four_site_semantics="Four copies share designed sequence; native thermal coordinates retained. Single-L4 source contexts do not prove four-site TS compatibility. Future screening uses approved four unguided L4 and positive-phi E-S gate separately.",
        science_limits=[
            "PMF sampling not converged; BGP maximum is coordinate-dependent, not a verified activation barrier",
            "No PES saddle, committor, optimized TS or verified intermediate",
            "Weight ESS is not independent sample count; shoulders not standalone stabilization objectives",
            "Peak parent must remain mandatory; screen retained E-S compatibility and assembly with matched WT controls",
            "Selection spans different source lineages and native times; no thermal independence claim",
            "Existing native Thr/phi diagnostics must not substitute for E-S positive-phi screening",
        ],
        checks=dict(
            restart_tests_passed=5,
            ruff_passed=True,
            new_orchestration_coverage="not measured",
            no_sequences_generated=True,
            no_Boltz_or_MD_launched=True,
        ),
        executed_review_source_snapshot=str(HERE / "source/review_executed.py"),
        executed_review_source_sha256=sha(HERE / "source/review_executed.py"),
    )
    for name, value in [
        ("three_state_selection.json", report),
        ("three_state_generation_plan_review_ready.json", plan),
    ]:
        with (HERE / name).open("x") as handle:
            json.dump(value, handle, indent=2, allow_nan=False)
            handle.write("\n")
    hashes = {
        str(p.relative_to(HERE)): sha(p)
        for p in HERE.rglob("*")
        if p.is_file()
        and "__pycache__" not in str(p)
        and p.name != "artifact_sha256.json"
    }
    with (HERE / "artifact_sha256.json").open("x") as handle:
        json.dump(hashes, handle, indent=2, allow_nan=False)
        handle.write("\n")


if __name__ == "__main__":
    main()
